// orbit: integrate one charged-particle orbit from a JSON config and write a CSV
// (plus a JSON sidecar). PLAN section 3.3.
//
//   orbit <config.json> [out.csv]
//
// Config (see configs/orbit_generic.json):
//   "spacetime", "field"   : model blocks (field inherits a, Q from the spacetime block)
//   "particle"             : {"qt": q/mu, "mu": 1}
//   "initial"              : {"r", "theta", "phi", "t", "p_r", "p_theta", "L"}  (p_t is solved
//                            from the mass shell, future-directed root; E = -p_t is reported)
//   "integrator"           : {"type": rk4|dopri5|gauss_legendre, rtol, atol, h, lambda_max,
//                            max_steps, output_every, ...}
//   "events"               : {"eps_ring", "eps_axis", "r_escape"}
//   "output"               : {"csv": "data/m3/orbit.csv"}  (the 2nd command-line argument wins)
//
// Drift columns dH, dE, dL, dK are |X - X0| / max(1, |X0|) (NaN dK if the model has no Carter
// constant). R_resid = (Delta p_r)^2 - R(r) vanishes on a true orbit; Theta is Theta(theta),
// which must stay >= 0 (it equals p_theta^2).
#include <chrono>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <variant>
#include <vector>

#include <nlohmann/json.hpp>

#include "halo/hamiltonian.hpp"
#include "halo/invariants.hpp"
#include "halo/io.hpp"
#include "halo/orbit.hpp"
#include "halo/registry.hpp"

namespace {

using nlohmann::json;
using namespace halo;

double drift(double x, double x0) { return std::abs(x - x0) / std::max(1.0, std::abs(x0)); }

}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc < 2) {
            std::cerr << "usage: orbit <config.json> [out.csv]\n";
            return 2;
        }
        const json cfg = read_json_file(argv[1]);
        std::string csv_path = argc >= 3 ? argv[2] : cfg.at("output").at("csv").get<std::string>();
        if (const auto parent = std::filesystem::path(csv_path).parent_path(); !parent.empty())
            std::filesystem::create_directories(parent);

        const json& jst = cfg.at("spacetime");
        const auto spacetime = make_spacetime(jst);
        const auto field = make_field(inherit_params(cfg.at("field"), jst));
        const auto integrator = make_integrator(cfg.at("integrator"));
        const ParticleParams part = particle_params_from_json(cfg.at("particle"));
        const IntegrationConfig icfg = integration_config_from_json(cfg.at("integrator"));
        const EventConfig ecfg = event_config_from_json(cfg.value("events", json::object()));
        const long output_every = cfg.at("integrator").value("output_every", 1L);
        if (output_every < 1) throw std::runtime_error("integrator.output_every must be >= 1");
        const json& ini = cfg.at("initial");

        int exit_code = 0;
        std::visit(
            [&](const auto& sp, const auto& fl, const auto& integ) {
                const auto sys = make_system(sp, fl, part.qt, part.mu);

                // Initial state: x, p_r, p_theta, p_phi given; p_t from the mass shell.
                State<double> s0;
                s0.x = {ini.value("t", 0.0), ini.at("r").get<double>(), ini.at("theta").get<double>(),
                        ini.value("phi", 0.0)};
                const double p_r = ini.value("p_r", 0.0), p_th = ini.value("p_theta", 0.0);
                const double L = ini.value("L", part.L);
                const double p_t = mass_shell_p_t(sys, s0.x, p_r, p_th, L);
                if (!std::isfinite(p_t)) {
                    std::cerr << "orbit: the initial point is in a forbidden region (no real p_t)\n";
                    exit_code = 1;
                    return;
                }
                s0.p = {p_t, p_r, p_th, L};
                const Vec8 y0 = pack(s0);
                const Invariants inv0 = invariants(sys, y0);

                const std::vector<std::string> columns = {
                    "lambda", "t", "r", "theta", "phi", "p_t", "p_r", "p_theta", "p_phi", "h",
                    "H", "E", "L", "K", "dH", "dE", "dL", "dK", "R_resid", "Theta"};
                CsvWriter csv(csv_path, columns);

                const double nan = std::numeric_limits<double>::quiet_NaN();
                // NaN stays NaN in the summary (a NaN drift must not look like "no drift").
                double max_dH = 0, max_dE = 0, max_dL = 0;
                double max_dK = HasCarter<std::decay_t<decltype(sp)>> ? 0.0 : nan;
                double min_h = std::numeric_limits<double>::infinity(), max_h = 0;
                double max_R_resid = 0, min_Theta = std::numeric_limits<double>::infinity();
                // Sticky NaN: once a value is NaN the maximum stays NaN.
                const auto track = [](double& m, double v) { if (!std::isnan(m) && (std::isnan(v) || v > m)) m = v; };
                long row_count = 0, call_count = 0;
                const auto write_row = [&](double lambda, const Vec8& y, double h) {
                    const Invariants iv = invariants(sys, y);
                    const double dH = drift(iv.H, inv0.H), dE = drift(iv.E, inv0.E),
                                 dL = drift(iv.L, inv0.L), dK = drift(iv.K, inv0.K);
                    const double Rr = radial_residual(sys, y), Th = carter_Theta(sys, y(2), iv);
                    track(max_dH, dH); track(max_dE, dE); track(max_dL, dL);
                    track(max_dK, dK);
                    if (std::isfinite(Rr)) max_R_resid = std::max(max_R_resid, std::abs(Rr));
                    if (std::isfinite(Th)) min_Theta = std::min(min_Theta, Th);
                    if (h > 0) { min_h = std::min(min_h, h); max_h = std::max(max_h, h); }
                    csv.row({lambda, y(0), y(1), y(2), y(3), y(4), y(5), y(6), y(7), h, iv.H, iv.E,
                             iv.L, iv.K, dH, dE, dL, dK, Rr, Th});
                    ++row_count;
                };

                const auto t_start = std::chrono::steady_clock::now();
                Vec8 last_y = y0;
                double last_lambda = 0.0, last_h = 0.0;
                const OrbitResult res = integrate_orbit(
                    sys, integ, y0, icfg, ecfg, [&](double lambda, const Vec8& y, double h) {
                        last_y = y; last_lambda = lambda; last_h = h;
                        if (call_count++ % output_every == 0) write_row(lambda, y, h);
                    });
                // Always write the final state (it may have been skipped by decimation).
                if ((call_count - 1) % output_every != 0) write_row(last_lambda, last_y, last_h);
                const double wall = std::chrono::duration<double>(
                                        std::chrono::steady_clock::now() - t_start).count();

                json summary = {
                    {"stop_reason", std::string(to_string(res.reason))},
                    {"accepted_steps", res.steps}, {"rejected_steps", res.rejected},
                    {"lambda_end", res.lambda}, {"wall_seconds", wall},
                    {"E", -p_t}, {"L", L}, {"K", inv0.K}, {"H0", inv0.H},
                    {"max_drift", {{"H", max_dH}, {"E", max_dE}, {"L", max_dL}, {"K", max_dK}}},
                    {"max_abs_R_residual", max_R_resid},
                    {"min_Theta", std::isinf(min_Theta) ? nan : min_Theta},
                    {"step_h", {{"min", std::isinf(min_h) ? 0.0 : min_h}, {"max", max_h}}},
                    {"final_state", json::array({res.y(0), res.y(1), res.y(2), res.y(3), res.y(4),
                                                 res.y(5), res.y(6), res.y(7)})},
                    {"spacetime", std::string(sp.name())}, {"field", std::string(fl.name())},
                    {"integrator", std::string(integ.name())}, {"rows", row_count}};
                write_sidecar(csv_path, "orbit", columns, cfg, summary);
                std::cout << summary.dump(2) << "\n";
            },
            spacetime, field, integrator);
        return exit_code;
    } catch (const std::exception& e) {
        std::cerr << "orbit: " << e.what() << "\n";
        return 1;
    }
}
