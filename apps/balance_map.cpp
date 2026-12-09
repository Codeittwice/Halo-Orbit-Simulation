// balance_map: where can a circular orbit sit? (PLAN section 4b, M6b)
//
//   balance_map <config.json> [out.csv]
//
// config "mode": "A" (Kovar Fig. 7 style) or "B" (Li et al. Fig. 10 style).
//  A: fixed spin and theta0 (from "scan"), grid over (r0, Q). At each point solve A_r = A_theta = 0 for
//     (omega, qt). One row per solution (nsol = 0 rows have NaN omega/qt, to draw "no orbit" regions).
//     stable = Hessian of E_eff (L, E from u^mu) positive definite. Q replaces the spacetime's Q/Q2.
//  B: fixed (a, Q, qt, r0): A_theta on a grid of (theta, omega); non-timelike cells are NaN.
#include <cmath>
#include <filesystem>
#include <iostream>
#include <variant>

#include <nlohmann/json.hpp>

#include "halo/effective_potential.hpp"
#include "halo/force_balance.hpp"
#include "halo/halo_finder.hpp"
#include "halo/io.hpp"
#include "halo/registry.hpp"

int main(int argc, char** argv) {
    using namespace halo;
    using nlohmann::json;
    try {
        if (argc < 2) { std::cerr << "usage: balance_map <config.json> [out.csv]\n"; return 2; }
        const json cfg = read_json_file(argv[1]);
        const std::string csv_path = argc >= 3 ? argv[2] : cfg.at("output").at("csv").get<std::string>();
        if (const auto parent = std::filesystem::path(csv_path).parent_path(); !parent.empty())
            std::filesystem::create_directories(parent);
        const std::string mode = cfg.at("mode").get<std::string>();
        const json& sc = cfg.at("scan");
        const double nan = std::numeric_limits<double>::quiet_NaN();
        BalanceSearch bs;
        if (cfg.contains("balance")) {
            bs.omega_max = cfg["balance"].value("omega_max", bs.omega_max);
            bs.omega_steps = cfg["balance"].value("omega_steps", bs.omega_steps);
        }
        long rows = 0, found = 0;
        if (mode == "A") {
            const std::vector<std::string> columns = {"r", "Q", "theta", "nsol", "omega", "qt", "ut", "E", "L", "stable", "eig1", "eig2"};
            CsvWriter csv(csv_path, columns);
            const int Nr = sc.at("Nr").get<int>(), NQ = sc.at("NQ").get<int>();
            const double theta = sc.at("theta0").get<double>();
            for (int iq = 0; iq < NQ; ++iq) {
                const double Q = sc.at("Q_min").get<double>() + (sc.at("Q_max").get<double>() - sc.at("Q_min").get<double>()) * iq / std::max(1, NQ - 1);
                json jst = cfg.at("spacetime");
                jst.erase("Q2");
                jst["Q"] = Q;
                const auto spacetime = make_spacetime(jst);
                const auto field = make_field(inherit_params(cfg.at("field"), jst));
                std::visit(
                    [&](const auto& sp, const auto& fl) {
                        for (int ir = 0; ir < Nr; ++ir) {
                            const double r = sc.at("r_min").get<double>() + (sc.at("r_max").get<double>() - sc.at("r_min").get<double>()) * ir / std::max(1, Nr - 1);
                            const auto sols = solve_balance(sp, fl, r, theta, bs);
                            ++rows;
                            if (sols.empty()) { csv.row({r, Q, theta, 0, nan, nan, nan, nan, nan, nan, nan, nan}); continue; }
                            for (const auto& s : sols) {
                                ++found;
                                // E, L from u^mu: pi_mu = u_mu (per unit mass), p = pi + qt A
                                const std::array<double, 4> x = {0.0, r, theta, 0.0};
                                const Mat4<double> g = sp.template g<double>(x);
                                const Vec4<double> A = fl.template A<double>(x);
                                const double u_t = s.ut * (g(0, 0) + s.omega * g(0, 3)), u_ph = s.ut * (g(3, 0) + s.omega * g(3, 3));
                                const double E = -(u_t + s.qt * A(0)), L = u_ph + s.qt * A(3);
                                const auto sys = make_system(sp, fl, s.qt, 1.0);
                                double e1 = nan, e2 = nan;
                                if (std::isfinite(E_eff<double>(sys, L, r, theta))) hessian_eigenvalues(hessian_E_eff(sys, L, r, theta), e1, e2);
                                csv.row({r, Q, theta, static_cast<double>(sols.size()), s.omega, s.qt, s.ut, E, L,
                                         (e1 > 0 && e2 > 0) ? 1.0 : 0.0, e1, e2});
                            }
                        }
                    },
                    spacetime, field);
            }
            write_sidecar(csv_path, "balance_map_A", columns, cfg, {{"grid_points", rows}, {"solutions", found}});
        } else if (mode == "B") {
            const std::vector<std::string> columns = {"theta", "omega", "A_theta", "A_r", "timelike"};
            CsvWriter csv(csv_path, columns);
            const json& jst = cfg.at("spacetime");
            const auto spacetime = make_spacetime(jst);
            const auto field = make_field(inherit_params(cfg.at("field"), jst));
            const ParticleParams part = particle_params_from_json(cfg.at("particle"));
            const double r = sc.at("r0").get<double>();
            const int Nt = sc.at("Ntheta").get<int>(), Nw = sc.at("Nomega").get<int>();
            std::visit(
                [&](const auto& sp, const auto& fl) {
                    for (int it = 0; it < Nt; ++it) {
                        const double th = sc.at("theta_min").get<double>() + (sc.at("theta_max").get<double>() - sc.at("theta_min").get<double>()) * it / (Nt - 1);
                        for (int iw = 0; iw < Nw; ++iw) {
                            const double w = sc.at("omega_min").get<double>() + (sc.at("omega_max").get<double>() - sc.at("omega_min").get<double>()) * iw / (Nw - 1);
                            const BalanceTerms t = balance_terms(sp, fl, r, th, w, part.qt);
                            ++rows;
                            csv.row({th, w, t.timelike ? t.A_theta() : nan, t.timelike ? t.A_r() : nan, t.timelike ? 1.0 : 0.0});
                        }
                    }
                },
                spacetime, field);
            write_sidecar(csv_path, "balance_map_B", columns, cfg, {{"grid_points", rows}});
        } else {
            throw std::runtime_error("mode must be \"A\" or \"B\"");
        }
        std::cout << "mode " << mode << ": " << rows << " grid points, " << found << " solutions -> " << csv_path << "\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "balance_map: " << e.what() << "\n";
        return 1;
    }
}
