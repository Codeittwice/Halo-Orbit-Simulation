// compute.hpp: everything halo_gui computes, as plain functions on the validated C++ core.
//
// No physics lives here: each function builds a JSON config, asks the registry for the models
// (make_spacetime / make_field / make_integrator, exactly like apps/halo.cpp and apps/orbit.cpp)
// and calls find_stationary_points / analyze / confirm_orbit / integrate_orbit. The GUI (halo_gui.cpp)
// only draws these results, so a number on screen is a number the command-line apps would give.
#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <functional>
#include <future>
#include <limits>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <variant>
#include <vector>

#include <nlohmann/json.hpp>

#include "halo/confirm.hpp"
#include "halo/fft.hpp"
#include "halo/halo_finder.hpp"
#include "halo/hamiltonian.hpp"
#include "halo/invariants.hpp"
#include "halo/io.hpp"
#include "halo/orbit.hpp"
#include "halo/registry.hpp"

namespace gui {

using nlohmann::json;
constexpr double kPi = 3.14159265358979323846;

// ---- Parameters (what the left panel edits) ----------------------------------------------------

struct Params {
    int model = 0;  // 0 = Kerr-Newman (electric charge), 1 = dyonic Kerr-Newman (adds magnetic charge P)
    double a = 0.7745966692414834;   // sqrt(0.6)   (PLAN section 8 literal parameters)
    double Q = 0.9746794344808963;   // sqrt(0.95)
    double P = 0.0;
    double qt = -5.0;                // particle charge-to-mass ratio
    double L = 0.5;                  // angular momentum (L = 1 has no halo, see docs/validation_log.md)
    double mu = 1.0;
    halo::SearchConfig search = [] { halo::SearchConfig s; s.r_min = 0.3; s.r_max = 6.0; s.theta_min = 0.2; return s; }();
    halo::ConfirmConfig confirm;
};

inline json to_config(const Params& p) {
    json spacetime = {{"type", p.model == 1 ? "dyonic_kn" : "kerr_newman"}, {"M", 1.0}, {"a", p.a}, {"Q", p.Q},
                      {"convention", "internal"}};
    if (p.model == 1) spacetime["P"] = p.P;
    json cfg;
    cfg["spacetime"] = spacetime;
    cfg["field"] = {{"type", p.model == 1 ? "kn_dyonic" : "kn_charge"}};
    cfg["particle"] = {{"qt", p.qt}, {"L", p.L}, {"mu", p.mu}};
    const auto& s = p.search;
    cfg["search"] = {{"r_min", s.r_min}, {"r_max", s.r_max}, {"Nr", s.Nr}, {"Ntheta", s.Ntheta},
                     {"theta_min", s.theta_min}, {"grad_tol", s.grad_tol}, {"newton_max_iter", s.newton_max_iter},
                     {"dedupe_tol", s.dedupe_tol}, {"equatorial_tol", s.equatorial_tol},
                     {"max_halvings", s.max_halvings}, {"armijo", s.armijo},
                     {"max_position_uncertainty", s.max_position_uncertainty}};
    const auto& c = p.confirm;
    cfg["confirm"] = {{"delta", c.delta}, {"n_periods", c.n_periods}, {"steps_per_period", c.steps_per_period},
                      {"samples_per_period", c.samples_per_period}, {"small_response", c.small_response},
                      {"growth_allowed", c.growth_allowed}, {"diverge_dev", c.diverge_dev},
                      {"freq_window", c.freq_window}, {"peak_to_median", c.peak_to_median}};
    return cfg;
}

// Fill Params from a config file written by halo/orbit (a/Q or a2/Q2, "internal" convention only).
inline Params params_from_config(const json& cfg) {
    Params p;
    const json& st = cfg.at("spacetime");
    p.model = st.value("type", "kerr_newman") == "dyonic_kn" ? 1 : 0;
    const halo::SpacetimeParams sp = halo::spacetime_params_from_json(st);
    p.a = sp.a;
    p.Q = sp.Q;
    p.P = st.value("P", 0.0);
    const halo::ParticleParams part = halo::particle_params_from_json(cfg.at("particle"));
    p.qt = part.qt;
    p.L = part.L;
    p.mu = part.mu;
    p.search = halo::search_config_from_json(cfg.value("search", json::object()));
    p.confirm = halo::confirm_config_from_json(cfg.value("confirm", json::object()));
    return p;
}

// Build the System for a config and hand it (and L) to f. All variants must return the same type.
template <class F>
auto with_system(const json& cfg, F&& f) {
    using namespace halo;
    const json& jst = cfg.at("spacetime");
    const auto spacetime = make_spacetime(jst);
    const auto field = make_field(inherit_params(cfg.at("field"), jst));
    const ParticleParams part = particle_params_from_json(cfg.at("particle"));
    return std::visit(
        [&](const auto& sp, const auto& fl) { return f(make_system(sp, fl, part.qt, part.mu), part.L); },
        spacetime, field);
}

// ---- Stationary points -------------------------------------------------------------------------

struct FinderResult {
    std::vector<halo::HaloReport> reps;
    std::vector<halo::NewtonTrace> traces;
    double ms = 0.0;
    std::string error;
};

inline FinderResult run_finder(const Params& p, bool want_traces) {
    FinderResult out;
    try {
        const auto t0 = std::chrono::steady_clock::now();
        out = with_system(to_config(p), [&](const auto& sys, double L) {
            FinderResult r;
            const auto pts = halo::find_stationary_points(sys, L, p.search, want_traces ? &r.traces : nullptr);
            for (const auto& pt : pts) r.reps.push_back(halo::analyze(sys, L, pt));
            return r;
        });
        out.ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    } catch (const std::exception& e) {
        out.error = e.what();
    }
    return out;
}

// ---- Energy landscape in the meridional plane --------------------------------------------------

// (rho, z) -> (r, theta) for the oblate spheroidal map rho = sqrt(r^2 + a^2) sin(theta), z = r cos(theta).
inline bool meridional_to_polar(double a, double rho, double z, double& r, double& theta) {
    const double t = rho * rho + z * z - a * a;
    const double r2 = 0.5 * (t + std::sqrt(t * t + 4.0 * a * a * z * z));
    if (!(r2 > 1e-12)) return false;
    r = std::sqrt(r2);
    theta = std::acos(std::clamp(z / r, -1.0, 1.0));
    return true;
}
inline std::array<double, 2> polar_to_meridional(double a, double r, double theta) {
    return {std::sqrt(r * r + a * a) * std::sin(theta), r * std::cos(theta)};
}

struct Landscape {
    int n = 0;
    double R = 0;
    std::vector<float> E;  // n x n, row 0 = z = +R; NaN = forbidden (D < 0). Mirrored in rho.
    std::string error;
};

inline Landscape run_landscape(const Params& p, double R, int n) {
    Landscape ls;
    ls.n = n;
    ls.R = R;
    ls.E.assign(static_cast<std::size_t>(n) * n, std::numeric_limits<float>::quiet_NaN());
    try {
        with_system(to_config(p), [&](const auto& sys, double L) {
            const int half = n / 2;
            for (int j = 0; j < n; ++j) {
                const double z = (1.0 - 2.0 * (j + 0.5) / n) * R;
                for (int i = half; i < n; ++i) {
                    const double rho = ((i + 0.5) / n * 2.0 - 1.0) * R;
                    double r = 0, th = 0;
                    if (!meridional_to_polar(p.a, rho, z, r, th)) continue;
                    th = std::clamp(th, 1e-4, kPi - 1e-4);
                    const double e = halo::E_eff<double>(sys, L, r, th);
                    const float ef = std::isfinite(e) ? static_cast<float>(e) : std::numeric_limits<float>::quiet_NaN();
                    ls.E[static_cast<std::size_t>(j) * n + i] = ef;
                    ls.E[static_cast<std::size_t>(j) * n + (n - 1 - i)] = ef;
                }
            }
            return 0;
        });
    } catch (const std::exception& e) {
        ls.error = e.what();
    }
    return ls;
}

// ---- Cancellable background tasks --------------------------------------------------------------

template <class T>
class Task {
public:
    std::atomic<bool> cancel{false};
    std::atomic<double> progress{0.0};

    template <class F>
    void start(F f) {
        cancel = false;
        progress = 0.0;
        fut_ = std::async(std::launch::async, [this, f = std::move(f)]() mutable { return f(cancel, progress); });
    }
    bool running() const { return fut_.valid(); }
    // true (and out filled) exactly once when a started task has finished
    bool poll(T& out) {
        if (fut_.valid() && fut_.wait_for(std::chrono::seconds(0)) == std::future_status::ready) {
            out = fut_.get();
            return true;
        }
        return false;
    }
    ~Task() {
        cancel = true;
        if (fut_.valid()) fut_.wait();
    }

private:
    std::future<T> fut_;
};

// ---- Dynamic confirmation (Gauss-Legendre + FFT) -----------------------------------------------

struct ConfirmOut {
    halo::ConfirmResult c;
    halo::Epicyclic ep;
    double r0 = 0, th0 = 0;
    std::vector<double> om_r, mag_r, om_th, mag_th;  // amplitude spectra of r(lambda), theta(lambda)
    std::string error;
};

inline ConfirmOut run_confirm(const Params& p, const halo::HaloReport& rep, std::atomic<bool>& cancel,
                              std::atomic<double>& progress) {
    ConfirmOut out;
    try {
        (void)cancel;
        out = with_system(to_config(p), [&](const auto& sys, double L) {
            ConfirmOut o;
            o.r0 = rep.point.r;
            o.th0 = rep.point.theta;
            o.ep = rep.epicyclic;
            o.c = halo::confirm_orbit(sys, L, rep.point, rep.epicyclic, p.confirm);
            return o;
        });
        const auto& c = out.c;
        if (c.lambda.size() > 8) {
            const double dt = c.lambda[1] - c.lambda[0];
            std::vector<double> dr(c.r.size()), dth(c.theta.size());
            for (std::size_t k = 0; k < c.r.size(); ++k) { dr[k] = c.r[k] - out.r0; dth[k] = c.theta[k] - out.th0; }
            auto sr = halo::amplitude_spectrum(dr, dt);
            auto st = halo::amplitude_spectrum(dth, dt);
            out.om_r = std::move(sr.omega); out.mag_r = std::move(sr.magnitude);
            out.om_th = std::move(st.omega); out.mag_th = std::move(st.magnitude);
        }
    } catch (const std::exception& e) {
        out.error = e.what();
    }
    progress = 1.0;
    return out;
}

// ---- General orbit integration (any integrator) ------------------------------------------------

struct OrbitIn {
    std::string integrator = "gauss_legendre";  // rk4 | dopri5 | gauss_legendre
    double r = 1.1119, theta = 0.6927, p_r = 1e-3, p_theta = 0.0, L = 0.5;
    double h = 0.02, lambda_max = 2000.0, rtol = 1e-10, atol = 1e-12;
    int output_every = 5;
    double r_escape = 1e3;
};

struct OrbitOut {
    std::vector<double> lambda, r, theta, dH, dE, dL, dK;
    std::vector<std::array<double, 2>> poincare;  // (r, p_r) at upward crossings of theta = starting theta
    std::string stop;
    long steps = 0, rejected = 0;
    double wall = 0.0, E = 0.0, K = std::numeric_limits<double>::quiet_NaN();
    std::string error;
};

inline OrbitOut run_orbit(const Params& p, const OrbitIn& in, std::atomic<bool>& cancel, std::atomic<double>& progress) {
    OrbitOut out;
    try {
        json cfg = to_config(p);
        json integ = {{"type", in.integrator}, {"rtol", in.rtol}, {"atol", in.atol}, {"h", in.h},
                      {"lambda_max", in.lambda_max}};
        const auto integrator = halo::make_integrator(integ);
        const halo::IntegrationConfig icfg = halo::integration_config_from_json(integ);
        halo::EventConfig ev = halo::event_config_from_json(json{{"r_escape", in.r_escape}});
        cfg["particle"]["L"] = in.L;
        out = with_system(cfg, [&](const auto& sys, double L) {
            return std::visit(
                [&](const auto& integ_obj) {
                    OrbitOut o;
                    halo::State<double> s0;
                    s0.x = {0.0, in.r, in.theta, 0.0};
                    const double pt = halo::mass_shell_p_t(sys, s0.x, in.p_r, in.p_theta, L);
                    if (!std::isfinite(pt)) { o.error = "initial point is forbidden (no real p_t): D < 0 there"; return o; }
                    s0.p = {pt, in.p_r, in.p_theta, L};
                    const halo::Vec8 y0 = halo::pack(s0);
                    const halo::Invariants i0 = halo::invariants(sys, y0);
                    o.E = i0.E;
                    o.K = i0.K;
                    const auto drift = [](double x, double x0) { return std::abs(x - x0) / std::max(1.0, std::abs(x0)); };
                    long calls = 0;
                    const double section = in.theta;  // Poincare section: theta = starting theta, crossed upward
                    double prev_s = 0.0;
                    const auto t0 = std::chrono::steady_clock::now();
                    const halo::OrbitResult res = halo::integrate_orbit(
                        sys, integ_obj, y0, icfg, ev, [&](double lam, const halo::Vec8& y, double) {
                            const double s = y(2) - section;
                            if (calls > 1 && prev_s < 0.0 && s >= 0.0) o.poincare.push_back({y(1), y(5)});
                            prev_s = s;
                            if (calls++ % in.output_every == 0) {
                                const halo::Invariants iv = halo::invariants(sys, y);
                                o.lambda.push_back(lam); o.r.push_back(y(1)); o.theta.push_back(y(2));
                                o.dH.push_back(drift(iv.H, i0.H)); o.dE.push_back(drift(iv.E, i0.E));
                                o.dL.push_back(drift(iv.L, i0.L)); o.dK.push_back(drift(iv.K, i0.K));
                                progress = lam / in.lambda_max;
                            }
                            return !cancel.load();
                        });
                    o.wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                    o.stop = std::string(halo::to_string(res.reason));
                    o.steps = res.steps;
                    o.rejected = res.rejected;
                    return o;
                },
                integrator);
        });
    } catch (const std::exception& e) {
        out.error = e.what();
    }
    progress = 1.0;
    return out;
}

// ---- Parameter scan ----------------------------------------------------------------------------

constexpr const char* kScanNames[] = {"L (angular momentum)", "q~ (charge/mass)", "a (spin)", "Q (charge)", "P (magnetic charge)"};

inline void set_scan_param(Params& p, int which, double v) {
    switch (which) {
        case 0: p.L = v; break;
        case 1: p.qt = v; break;
        case 2: p.a = v; break;
        case 3: p.Q = v; break;
        default: p.P = v; break;
    }
}

struct ScanIn { int param = 0; double lo = 0.0, hi = 1.5; int n = 60; };
struct ScanPoint { double x = 0, r = 0, theta = 0, E = 0, eig1 = 0, eig2 = 0; int type = 3; bool equatorial = false; };
struct ScanOut { std::vector<ScanPoint> pts; double ms = 0; int points_with_halo_min = 0; std::string error; };

inline ScanOut run_scan(const Params& base, const ScanIn& in, std::atomic<bool>& cancel, std::atomic<double>& progress) {
    ScanOut out;
    try {
        const auto t0 = std::chrono::steady_clock::now();
        std::vector<std::vector<ScanPoint>> rows(static_cast<std::size_t>(in.n));
        std::atomic<int> next{0}, done{0};
        std::atomic<bool> failed{false};
        std::string first_error;
        std::mutex err_mutex;
        const unsigned nthreads = std::max(1u, std::thread::hardware_concurrency());
        std::vector<std::thread> pool;
        for (unsigned t = 0; t < nthreads; ++t)
            pool.emplace_back([&] {
                while (!cancel.load() && !failed.load()) {
                    const int i = next.fetch_add(1);
                    if (i >= in.n) break;
                    try {
                        Params p = base;
                        const double x = in.n > 1 ? in.lo + (in.hi - in.lo) * i / (in.n - 1) : in.lo;
                        set_scan_param(p, in.param, x);
                        with_system(to_config(p), [&](const auto& sys, double L) {
                            for (const auto& pt : halo::find_stationary_points(sys, L, p.search, nullptr))
                                rows[static_cast<std::size_t>(i)].push_back(
                                    {x, pt.r, pt.theta, pt.E, pt.eig1, pt.eig2, static_cast<int>(pt.type), pt.equatorial});
                            return 0;
                        });
                    } catch (const std::exception& e) {
                        std::lock_guard<std::mutex> lk(err_mutex);
                        if (first_error.empty()) first_error = e.what();
                        failed = true;
                    }
                    progress = static_cast<double>(++done) / in.n;
                }
            });
        for (auto& th : pool) th.join();
        out.error = first_error;
        for (auto& r : rows) {
            bool halo_min = false;
            for (auto& pt : r) {
                out.pts.push_back(pt);
                if (pt.type == 0 && !pt.equatorial) halo_min = true;
            }
            out.points_with_halo_min += halo_min ? 1 : 0;
        }
        out.ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    } catch (const std::exception& e) {
        out.error = e.what();
    }
    progress = 1.0;
    return out;
}

}  // namespace gui
