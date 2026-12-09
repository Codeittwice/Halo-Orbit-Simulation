// potential_map: E_eff(r, theta) on a grid (PLAN section 1.4, 4c). First version (M4).
//
//   potential_map <config.json> [out.csv]
//
// Config: "spacetime", "field", "particle" {qt, mu, L}, "grid" {Nr, Ntheta, r_min, r_max,
// log_r (bool), theta_min, theta_max}, "output" {"csv"}. For each cell writes E_eff, the
// discriminant D, whether the cell is forbidden (D < 0), the gradient and the Hessian of E_eff,
// and the meridional coordinates rho = sqrt(r^2 + a^2) sin(theta), z = r cos(theta) (a read from
// the spacetime block). The sidecar reports the number of forbidden cells.
#include <cmath>
#include <filesystem>
#include <iostream>
#include <variant>

#include <nlohmann/json.hpp>

#include "halo/effective_potential.hpp"
#include "halo/io.hpp"
#include "halo/registry.hpp"

int main(int argc, char** argv) {
    using namespace halo;
    using nlohmann::json;
    try {
        if (argc < 2) { std::cerr << "usage: potential_map <config.json> [out.csv]\n"; return 2; }
        const json cfg = read_json_file(argv[1]);
        const std::string csv_path = argc >= 3 ? argv[2] : cfg.at("output").at("csv").get<std::string>();
        if (const auto parent = std::filesystem::path(csv_path).parent_path(); !parent.empty())
            std::filesystem::create_directories(parent);

        const json& jst = cfg.at("spacetime");
        const auto spacetime = make_spacetime(jst);
        const auto field = make_field(inherit_params(cfg.at("field"), jst));
        const ParticleParams part = particle_params_from_json(cfg.at("particle"));
        const json& g = cfg.at("grid");
        const int Nr = g.at("Nr").get<int>(), Nt = g.at("Ntheta").get<int>();
        const double r0 = g.at("r_min").get<double>(), r1 = g.at("r_max").get<double>();
        const double t0 = g.at("theta_min").get<double>(), t1 = g.at("theta_max").get<double>();
        const bool log_r = g.value("log_r", false);
        // rho = sqrt(r^2 + a^2) sin(theta) is the Kerr-Newman (oblate) meridional radius; models without
        // a spin parameter "a" get a = 0 here, i.e. rho = r sin(theta).
        const double a = jst.contains("a") ? jst.at("a").get<double>() : (jst.contains("a2") ? std::sqrt(jst.at("a2").get<double>()) : 0.0);
        if (Nr < 2 || Nt < 2) throw std::runtime_error("grid.Nr and grid.Ntheta must be >= 2");

        const std::vector<std::string> columns = {"r", "theta", "rho", "z", "E_eff", "D", "forbidden",
                                                  "dE_dr", "dE_dtheta", "H_rr", "H_rtheta", "H_thetatheta"};
        CsvWriter csv(csv_path, columns);
        long forbidden = 0, total = 0;
        double e_min = std::numeric_limits<double>::infinity();
        std::visit(
            [&](const auto& sp, const auto& fl) {
                const auto sys = make_system(sp, fl, part.qt, part.mu);
                for (int i = 0; i < Nr; ++i) {
                    const double u = static_cast<double>(i) / (Nr - 1);
                    const double r = log_r ? r0 * std::pow(r1 / r0, u) : r0 + (r1 - r0) * u;
                    for (int j = 0; j < Nt; ++j) {
                        const double th = t0 + (t1 - t0) * j / (Nt - 1);
                        const double D = discriminant_D<double>(sys, part.L, r, th);
                        const double E = E_eff<double>(sys, part.L, r, th);
                        const bool bad = std::isnan(E);
                        ++total;
                        if (bad) ++forbidden; else e_min = std::min(e_min, E);
                        const double nan = std::numeric_limits<double>::quiet_NaN();
                        EffGradient gr{nan, nan};
                        EffHessian hs{nan, nan, nan};
                        if (!bad) { gr = gradient_E_eff(sys, part.L, r, th); hs = hessian_E_eff(sys, part.L, r, th); }
                        csv.row({r, th, std::sqrt(r * r + a * a) * std::sin(th), r * std::cos(th), E, D,
                                 bad ? 1.0 : 0.0, gr.r, gr.theta, hs.rr, hs.rtheta, hs.thetatheta});
                    }
                }
            },
            spacetime, field);
        write_sidecar(csv_path, "potential_map", columns, cfg,
                      {{"cells", total}, {"forbidden_cells", forbidden}, {"min_E_eff", std::isinf(e_min) ? std::numeric_limits<double>::quiet_NaN() : e_min}});
        std::cout << "cells " << total << ", forbidden (D<0 or NaN) " << forbidden << ", min E_eff " << e_min << "\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "potential_map: " << e.what() << "\n";
        return 1;
    }
}
