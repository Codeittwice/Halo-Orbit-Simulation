// inspect: dump every object we compute at a point, or on a grid, so it can be
// SEEN (PLAN section 4c-bis). First version (M1): metric, inverse, their
// product, Sigma, Delta, A_mu. Later milestones add derivatives, Hessians,
// force-balance terms, etc.
//
//   inspect point <config.json> <r> <theta> [out.json]
//       one JSON object, to out.json if given, else to stdout
//   inspect grid  <config.json> <Nr> <Ntheta> <r_min> <r_max> <out.csv>
//       writes a CSV on an (r, theta) grid plus <out.csv>.json (the sidecar)
//
// Works for any registered spacetime/field: the registry is visited once here
// and everything underneath is templated code.
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <variant>
#include <vector>

#include <nlohmann/json.hpp>

#include "halo/registry.hpp"

#ifndef HALO_GIT_HASH
#define HALO_GIT_HASH "unknown"
#endif

namespace {

using nlohmann::json;
constexpr double kPi = 3.14159265358979323846;

json to_json(const halo::Mat4<double>& m) {
    json rows = json::array();
    for (int i = 0; i < 4; ++i) {
        json row = json::array();
        for (int j = 0; j < 4; ++j) row.push_back(m(i, j));
        rows.push_back(row);
    }
    return rows;
}

json read_config(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open config file: " + path);
    return json::parse(in);
}

// Sigma and Delta exist only for models that provide them (e.g. Kerr-Newman).
template <class S>
void add_sigma_delta(json& out, const S& s, double r, double theta) {
    if constexpr (requires { s.template Sigma<double>(r, theta); }) {
        out["Sigma"] = s.template Sigma<double>(r, theta);
    }
    if constexpr (requires { s.template Delta<double>(r); }) {
        out["Delta"] = s.template Delta<double>(r);
    }
}

int run_point(const json& cfg, double r, double theta, const std::string& out_path) {
    const auto spacetime = halo::make_spacetime(cfg.at("spacetime"));
    std::visit(
        [&](const auto& s) {
            const std::array<double, 4> x = {0.0, r, theta, 0.0};
            const auto g = s.template g<double>(x);
            const auto gi = s.template g_inv<double>(x);
            json out;
            out["schema_version"] = 1;
            out["model"] = std::string(s.name());
            out["r"] = r;
            out["theta"] = theta;
            out["g"] = to_json(g);
            out["g_inv"] = to_json(gi);
            out["g_times_g_inv"] = to_json(g * gi);
            out["max_identity_error"] =
                (g * gi - halo::Mat4<double>::Identity()).cwiseAbs().maxCoeff();
            add_sigma_delta(out, s, r, theta);
            if (cfg.contains("field")) {
                const auto field = halo::make_field(
                    halo::inherit_params(cfg.at("field"), cfg.at("spacetime")));
                std::visit(
                    [&](const auto& f) {
                        const auto A = f.template A<double>(x);
                        out["field"] = std::string(f.name());
                        out["A"] = {A(0), A(1), A(2), A(3)};
                    },
                    field);
            }
            out["config"] = cfg;
            // Write to a file when asked (avoids shell redirection encodings), else stdout.
            if (out_path.empty()) {
                std::cout << std::setprecision(17) << out.dump(2) << "\n";
            } else {
                std::ofstream file(out_path);
                if (!file) throw std::runtime_error("cannot write " + out_path);
                file << std::setprecision(17) << out.dump(2) << "\n";
            }
        },
        spacetime);
    return 0;
}

int run_grid(const json& cfg, int Nr, int Nth, double r_min, double r_max,
             const std::string& csv_path) {
    const auto spacetime = halo::make_spacetime(cfg.at("spacetime"));
    std::visit(
        [&](const auto& s) {
            const std::vector<std::string> columns = {"r",      "theta",     "g_tt",  "g_tphi",
                                                      "g_rr",   "g_thetatheta", "g_phiphi",
                                                      "Sigma",  "Delta"};
            std::ofstream csv(csv_path);
            if (!csv) throw std::runtime_error("cannot write " + csv_path);
            csv << std::setprecision(17);
            for (std::size_t k = 0; k < columns.size(); ++k)
                csv << columns[k] << (k + 1 < columns.size() ? "," : "\n");
            const double nan = std::nan("");
            for (int i = 0; i < Nr; ++i) {
                const double r = r_min + (r_max - r_min) * i / (Nr - 1);
                for (int j = 0; j < Nth; ++j) {
                    const double theta = 0.02 + (kPi - 0.04) * j / (Nth - 1);
                    const auto g = s.template g<double>({0.0, r, theta, 0.0});
                    double sigma = nan, delta = nan;
                    if constexpr (requires { s.template Sigma<double>(r, theta); })
                        sigma = s.template Sigma<double>(r, theta);
                    if constexpr (requires { s.template Delta<double>(r); })
                        delta = s.template Delta<double>(r);
                    csv << r << "," << theta << "," << g(0, 0) << "," << g(0, 3) << "," << g(1, 1)
                        << "," << g(2, 2) << "," << g(3, 3) << "," << sigma << "," << delta << "\n";
                }
            }
            // Sidecar: self-describing output (PLAN section 2b).
            json side;
            side["schema_version"] = 1;
            side["app"] = "inspect grid";
            side["model"] = std::string(s.name());
            side["git_commit"] = HALO_GIT_HASH;
            side["columns"] = columns;
            side["grid"] = {{"Nr", Nr},      {"Ntheta", Nth}, {"r_min", r_min},
                            {"r_max", r_max}, {"order", "r-major: theta varies fastest"}};
            side["config"] = cfg;
            std::ofstream(csv_path + ".json") << side.dump(2) << "\n";
        },
        spacetime);
    return 0;
}

void usage() {
    std::cerr << "usage:\n  inspect point <config.json> <r> <theta> [out.json]\n"
                 "  inspect grid  <config.json> <Nr> <Ntheta> <r_min> <r_max> <out.csv>\n";
}

}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc >= 5 && std::string(argv[1]) == "point") {
            return run_point(read_config(argv[2]), std::stod(argv[3]), std::stod(argv[4]),
                             argc >= 6 ? argv[5] : "");
        }
        if (argc >= 8 && std::string(argv[1]) == "grid") {
            return run_grid(read_config(argv[2]), std::stoi(argv[3]), std::stoi(argv[4]),
                            std::stod(argv[5]), std::stod(argv[6]), argv[7]);
        }
        usage();
        return 2;
    } catch (const std::exception& e) {
        std::cerr << "inspect: " << e.what() << "\n";
        return 1;
    }
}
