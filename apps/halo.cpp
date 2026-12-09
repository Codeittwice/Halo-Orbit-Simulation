// halo: find and validate the stationary points of E_eff for one parameter set (PLAN section 4).
//
//   halo <config.json> [out.csv] [--trace trace.csv] [--confirm] [--confirm-orbit orbit.csv]
//
// Config (see configs/kovar_fig4b_literal.json): "spacetime" (a/Q or a2/Q2, convention "internal"),
// "field", "particle" {qt, L, mu}, "search" {r_min, r_max, Nr, theta_min, Ntheta, ...},
// "output" {"csv"}. Writes one CSV row per stationary point plus the JSON sidecar with the
// counts (grid forbidden cells are reported by potential_map). Frequencies omega_* are in the
// affine parameter lambda; omega_*_t = omega_* / p^t are in coordinate time (what an observer at
// infinity measures). `--trace` writes every Newton iterate (for the convergence animation).
// `--confirm` integrates every stationary point with a perturbation (config block "confirm": delta,
// n_periods, ...) and writes <out>.confirm.csv; `--confirm-orbit` dumps r(lambda), theta(lambda) of the
// first stable halo minimum (or else the first point) for plotting.
#include <cmath>
#include <filesystem>
#include <iostream>
#include <string>
#include <variant>

#include <nlohmann/json.hpp>

#include "halo/confirm.hpp"
#include "halo/halo_finder.hpp"
#include "halo/io.hpp"
#include "halo/registry.hpp"

int main(int argc, char** argv) {
    using namespace halo;
    using nlohmann::json;
    try {
        std::string cfg_path, csv_arg, trace_path, orbit_path;
        bool do_confirm = false;
        for (int i = 1; i < argc; ++i) {
            const std::string a = argv[i];
            if (a == "--trace" && i + 1 < argc) trace_path = argv[++i];
            else if (a == "--confirm") do_confirm = true;
            else if (a == "--confirm-orbit" && i + 1 < argc) { orbit_path = argv[++i]; do_confirm = true; }
            else if (cfg_path.empty()) cfg_path = a;
            else csv_arg = a;
        }
        if (cfg_path.empty()) { std::cerr << "usage: halo <config.json> [out.csv] [--trace trace.csv]\n"; return 2; }
        const json cfg = read_json_file(cfg_path);
        const std::string csv_path = !csv_arg.empty() ? csv_arg : cfg.at("output").at("csv").get<std::string>();
        for (const std::string& p : {csv_path, trace_path, orbit_path})
            if (!p.empty())
                if (const auto parent = std::filesystem::path(p).parent_path(); !parent.empty())
                    std::filesystem::create_directories(parent);

        const json& jst = cfg.at("spacetime");
        const SpacetimeParams sp_params = spacetime_params_from_json(jst);
        const auto spacetime = make_spacetime(jst);
        const auto field = make_field(inherit_params(cfg.at("field"), jst));
        const ParticleParams part = particle_params_from_json(cfg.at("particle"));
        const SearchConfig scfg = search_config_from_json(cfg.value("search", json::object()));

        const std::vector<std::string> columns = {
            "a", "Q", "qt", "L", "r0", "theta0", "theta0_mirror", "E", "E2_lt_1", "E_lt_mu", "K", "type", "equatorial",
            "hess_eig1", "hess_eig2", "omega_r", "omega_theta", "omega_r_t", "omega_theta_t",
            "purely_imaginary", "residual_max", "grad_norm", "p_t_upper"};
        CsvWriter csv(csv_path, columns);
        // The "type" column is text: written through a second small writer would break the numeric
        // CSV reader, so it is encoded as an integer code (see sidecar "type_codes").
        bool orbit_written = false;
        json counts = {{"min", 0}, {"max", 0}, {"saddle", 0}, {"degenerate", 0}, {"halo_minima", 0}, {"halo_saddles", 0}};
        long rows = 0;
        const ConfirmConfig ccfg = confirm_config_from_json(cfg.value("confirm", json::object()));
        json confirm_summary = json::array();
        std::visit(
            [&](const auto& sp, const auto& fl) {
                const auto sys = make_system(sp, fl, part.qt, part.mu);
                std::vector<NewtonTrace> traces;
                const auto pts = find_stationary_points(sys, part.L, scfg, trace_path.empty() ? nullptr : &traces);
                std::cout << "stationary points: " << pts.size() << "\n";
                for (const auto& p : pts) {
                    const HaloReport r = analyze(sys, part.L, p);
                    counts[to_string(p.type)] = counts[to_string(p.type)].get<int>() + 1;
                    if (p.type == PointType::Minimum && !p.equatorial) counts["halo_minima"] = counts["halo_minima"].get<int>() + 1;
                    if (p.type == PointType::Saddle && !p.equatorial) counts["halo_saddles"] = counts["halo_saddles"].get<int>() + 1;
                    const double code = p.type == PointType::Minimum ? 0 : p.type == PointType::Maximum ? 1
                                        : p.type == PointType::Saddle ? 2 : 3;
                    csv.row({sp_params.a, sp_params.Q, part.qt, part.L, p.r, p.theta, 3.14159265358979323846 - p.theta,
                             p.E, r.E2_lt_1 ? 1.0 : 0.0, r.E_lt_mu ? 1.0 : 0.0, r.K, code, p.equatorial ? 1.0 : 0.0, p.eig1, p.eig2,
                             r.epicyclic.omega_r, r.epicyclic.omega_theta,
                             r.epicyclic.omega_r / r.p_t_upper, r.epicyclic.omega_theta / r.p_t_upper,
                             r.epicyclic.purely_imaginary ? 1.0 : 0.0, r.residual_max, p.grad_norm, r.p_t_upper});
                    ++rows;
                    if (do_confirm) {
                        const ConfirmResult c = confirm_orbit(sys, part.L, p, r.epicyclic, ccfg);
                        confirm_summary.push_back({{"r0", p.r}, {"theta0", p.theta}, {"type", to_string(p.type)},
                            {"equatorial", p.equatorial}, {"bounded", c.bounded}, {"diverged", c.diverged},
                            {"stop", std::string(to_string(c.reason))}, {"max_dr", c.max_dr}, {"max_dtheta", c.max_dtheta},
                            {"omega_jacobian", {r.epicyclic.omega_r, r.epicyclic.omega_theta}},
                            {"omega_fft", {c.fft_omega_1, c.fft_omega_2}}, {"rel_err", {c.rel_err_1, c.rel_err_2}},
                            {"growth_rate_measured", c.growth_rate}, {"growth_rate_jacobian", r.epicyclic.max_abs_re},
                            {"lambda_end", c.lambda_end}, {"steps", c.steps}});
                        std::cout << "    confirm: " << (c.diverged ? "DIVERGED" : (c.bounded ? "bounded" : "NOT bounded"))
                                  << "  max|dr|=" << c.max_dr << " max|dtheta|=" << c.max_dtheta
                                  << "  FFT rel err " << c.rel_err_1 << ", " << c.rel_err_2
                                  << "  growth " << c.growth_rate << " (jacobian " << r.epicyclic.max_abs_re << ")\n";
                        const bool want_orbit = !orbit_path.empty() && !orbit_written && (p.type == PointType::Minimum || rows == 1);
                        if (want_orbit) {
                            CsvWriter oc(orbit_path, {"lambda", "r", "theta"});
                            for (std::size_t k = 0; k < c.lambda.size(); ++k) oc.row({c.lambda[k], c.r[k], c.theta[k]});
                            orbit_written = true;
                        }
                    }
                    std::cout << "  " << to_string(p.type) << (p.equatorial ? " (equatorial)" : " (HALO)") << "  r=" << p.r
                              << " theta=" << p.theta << " E=" << p.E << " E^2<1: " << (r.E2_lt_1 ? "yes" : "no")
                              << "  eig=" << p.eig1 << "," << p.eig2 << "  residual_max=" << r.residual_max << "\n";
                }
                if (!trace_path.empty()) {
                    CsvWriter tcsv(trace_path, {"seed", "iter", "r", "theta", "grad_norm"});
                    for (std::size_t s = 0; s < traces.size(); ++s)
                        for (std::size_t k = 0; k < traces[s].steps.size(); ++k)
                            tcsv.row({double(s), double(k), traces[s].steps[k][0], traces[s].steps[k][1], traces[s].steps[k][2]});
                }
            },
            spacetime, field);
        write_sidecar(csv_path, "halo", columns, cfg,
                      {{"stationary_points", rows}, {"counts", counts},
                       {"type_codes", {{"0", "min"}, {"1", "max"}, {"2", "saddle"}, {"3", "degenerate"}}},
                       {"confirm", confirm_summary}});
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "halo: " << e.what() << "\n";
        return 1;
    }
}
