// confirm.hpp: dynamic confirmation of an orbit found by the halo finder (PLAN section 4 step 7).
//
// Start at (r0, theta0) with p_r and p_theta perturbed by delta, re-solve p_t onto the mass shell
// (same L), integrate with Gauss-Legendre (symplectic: no artificial damping or growth) for
// n_periods of the slowest oscillation, and record r(lambda), theta(lambda).
//   * stable orbit : max|r - r0| and max|theta - theta0| stay O(delta); the FFT peaks of r and
//                    theta sit at the Jacobian frequencies omega_r, omega_theta.
//   * unstable orbit: the deviation grows like exp(gamma lambda); the run is stopped once it is
//                    clearly diverged, and gamma is compared with the Jacobian's largest Re(eigenvalue).
#pragma once

#include <cmath>
#include <vector>

#include "halo/fft.hpp"
#include "halo/halo_finder.hpp"
#include "halo/integrators/gauss_legendre.hpp"
#include "halo/orbit.hpp"

namespace halo {

struct ConfirmConfig {
    double delta = 1e-6;              // perturbation of p_r and p_theta
    double n_periods = 1000;          // length of the run in periods of the slowest mode
    double steps_per_period = 400;    // Gauss-Legendre steps per period of the FASTEST mode
    int samples_per_period = 32;      // recorded samples per period of the fastest mode
    double small_response = 100.0;    // max deviation below small_response * delta also counts as bounded
    double growth_allowed = 2.0;      // bounded if the late-time amplitude is at most this multiple of the early amplitude
    double diverge_dev = 0.05;        // stop (diverged) once max(|dr|, |dtheta|) exceeds this
    double freq_window = 0.03;        // FFT peak searched within +-3 % of the Jacobian frequency
    double peak_to_median = 20.0;     // a peak counts as real if it exceeds the median by this factor
};

inline ConfirmConfig confirm_config_from_json(const nlohmann::json& j) {
    ConfirmConfig c;
    c.delta = j.value("delta", c.delta);
    c.n_periods = j.value("n_periods", c.n_periods);
    c.steps_per_period = j.value("steps_per_period", c.steps_per_period);
    c.samples_per_period = j.value("samples_per_period", c.samples_per_period);
    c.growth_allowed = j.value("growth_allowed", c.growth_allowed);
    c.diverge_dev = j.value("diverge_dev", c.diverge_dev);
    c.freq_window = j.value("freq_window", c.freq_window);
    c.peak_to_median = j.value("peak_to_median", c.peak_to_median);
    return c;
}

struct ConfirmResult {
    double max_dr = 0, max_dtheta = 0;      // max deviations from (r0, theta0)
    bool bounded = false;                    // ran the full time without growth of the oscillation amplitude
    bool diverged = false;
    double lambda_end = 0;
    long steps = 0;
    StopReason reason = StopReason::None;
    double steps_per_period_used = 0;
    // FFT frequencies matched to each Jacobian frequency (NaN if not found / not real)
    double fft_omega_1 = std::numeric_limits<double>::quiet_NaN(), fft_omega_2 = fft_omega_1;
    double rel_err_1 = std::numeric_limits<double>::quiet_NaN(), rel_err_2 = rel_err_1;
    double growth_rate = std::numeric_limits<double>::quiet_NaN();  // measured gamma if diverged
    std::vector<double> lambda, r, theta;    // the recorded samples
};

// Re-solve p_t for the perturbed state and return the initial 8D state.
template <class Sp, class Fl>
Vec8 perturbed_state(const System<Sp, Fl>& sys, double L, double r0, double theta0, double delta) {
    State<double> s;
    s.x = {0.0, r0, theta0, 0.0};
    s.p = {mass_shell_p_t(sys, s.x, delta, delta, L), delta, delta, L};
    return pack(s);
}

// ep: the Jacobian frequencies and growth rate of the orbit (analyze(...).epicyclic).
template <class Sp, class Fl>
ConfirmResult confirm_orbit_once(const System<Sp, Fl>& sys, double L, const StationaryPoint& pt, const Epicyclic& ep,
                                 const ConfirmConfig& cc) {
    ConfirmResult res;
    // periods (in lambda) of the oscillating modes known from the Jacobian; unstable orbits use a
    // fallback time scale from whatever oscillating frequency exists, else 1 / growth rate
    const double w1 = ep.omega_r, w2 = ep.omega_theta;
    double w_fast = std::max(std::isfinite(w1) ? w1 : 0.0, std::isfinite(w2) ? w2 : 0.0);
    double w_slow = std::min(std::isfinite(w1) ? w1 : 1e300, std::isfinite(w2) ? w2 : 1e300);
    const bool oscillating = w_fast > 0.0;
    if (!oscillating) { w_fast = w_slow = std::isfinite(ep.max_abs_re) && ep.max_abs_re > 0 ? ep.max_abs_re : 1.0; }
    const double T_fast = kTwoPi / w_fast, T_slow = kTwoPi / w_slow;

    const double h = T_fast / cc.steps_per_period;
    const long sample_every = std::max<long>(1, std::lround(cc.steps_per_period / cc.samples_per_period));
    IntegrationConfig icfg;
    icfg.h = h;
    icfg.lambda_max = cc.n_periods * T_slow;
    EventConfig ev;
    ev.r_escape = 1e6;
    const Vec8 y0 = perturbed_state(sys, L, pt.r, pt.theta, cc.delta);

    long idx = 0;
    std::vector<double> dev_lambda, dev_log;  // for the growth-rate fit
    const GaussLegendre gl;
    const OrbitResult orbit = integrate_orbit(sys, gl, y0, icfg, ev, [&](double lam, const Vec8& y, double) -> bool {
        const double dr = std::abs(y(1) - pt.r), dth = std::abs(y(2) - pt.theta);
        res.max_dr = std::max(res.max_dr, dr);
        res.max_dtheta = std::max(res.max_dtheta, dth);
        if (idx++ % sample_every == 0) {
            res.lambda.push_back(lam);
            res.r.push_back(y(1));
            res.theta.push_back(y(2));
            const double d = std::max(dr, dth);
            if (d > 0.0) { dev_lambda.push_back(lam); dev_log.push_back(std::log(d)); }
        }
        return std::max(dr, dth) < cc.diverge_dev;
    });
    res.reason = orbit.reason;
    res.lambda_end = orbit.lambda;
    res.steps = orbit.steps;
    res.diverged = orbit.reason == StopReason::ObserverStop;
    // Bounded = ran the full time AND the oscillation amplitude did not grow: the largest deviation in the last
    // third of the samples is at most growth_allowed times that of the first third. (An earlier version compared
    // with a fixed multiple of delta / omega; that is not scale-aware and gave false "unbounded" verdicts for
    // strongly charged orbits found by the M8 scan: see validation log, M8.)
    res.bounded = false;
    if (!res.diverged && orbit.reason == StopReason::MaxLambda && dev_log.size() >= 9) {
        const std::size_t third = dev_log.size() / 3;
        double m1 = -1e300, m3 = -1e300;
        for (std::size_t k = 0; k < third; ++k) m1 = std::max(m1, dev_log[k]);
        for (std::size_t k = dev_log.size() - third; k < dev_log.size(); ++k) m3 = std::max(m3, dev_log[k]);
        // ... OR the whole response stayed below small_response (a stable orbit answers a perturbation delta with
        // O(delta); amplitudes at the noise level of the integrator make the growth ratio meaningless).
        res.bounded = m3 <= m1 + std::log(cc.growth_allowed) ||
                      std::max(res.max_dr, res.max_dtheta) < cc.small_response * cc.delta;
    }

    if (res.diverged) {
        // Growth rate: slope of log(deviation) between the first crossings of 1e3 delta and 1e5 delta
        // (inside the exponential phase, after the initial transient and before nonlinearity).
        const double lo = std::log(1e3 * cc.delta), hi = std::log(std::min(1e5 * cc.delta, 0.5 * cc.diverge_dev));
        double l1 = -1, l2 = -1, v1 = 0, v2 = 0;
        for (std::size_t k = 0; k < dev_log.size(); ++k) {
            if (l1 < 0 && dev_log[k] >= lo) { l1 = dev_lambda[k]; v1 = dev_log[k]; }
            if (l2 < 0 && dev_log[k] >= hi) { l2 = dev_lambda[k]; v2 = dev_log[k]; break; }
        }
        if (l1 >= 0 && l2 > l1) res.growth_rate = (v2 - v1) / (l2 - l1);
    } else if (res.lambda.size() > 16) {
        const double dt = res.lambda[1] - res.lambda[0];
        const Spectrum sr = amplitude_spectrum(res.r, dt), st = amplitude_spectrum(res.theta, dt);
        const auto match = [&](double w, double& found, double& rel) {
            if (!std::isfinite(w)) return;
            const Peak pr = find_peak(sr, w * (1 - cc.freq_window), w * (1 + cc.freq_window));
            const Peak pt2 = find_peak(st, w * (1 - cc.freq_window), w * (1 + cc.freq_window));
            // the signal in which this mode is stronger relative to its own background
            const bool use_r = pr.median > 0 && (pt2.median <= 0 || pr.magnitude / pr.median >= pt2.magnitude / pt2.median);
            const Peak p = use_r ? pr : pt2;
            if (p.median > 0.0 && p.magnitude > cc.peak_to_median * p.median) {
                found = p.omega;
                rel = std::abs(p.omega - w) / w;
            }
        };
        match(w1, res.fft_omega_1, res.rel_err_1);
        match(w2, res.fft_omega_2, res.rel_err_2);
    }
    return res;
}

// The step is sized from the orbital frequency only; for strongly charged particles the flow has faster
// scales and the implicit Gauss-Legendre fixed-point solve can fail (found by the M8 scan). Retry with a
// halved step (up to max_retries times) before giving up; the result records the steps_per_period used.
template <class Sp, class Fl>
ConfirmResult confirm_orbit(const System<Sp, Fl>& sys, double L, const StationaryPoint& pt, const Epicyclic& ep,
                            ConfirmConfig cc, int max_retries = 4) {
    ConfirmResult r = confirm_orbit_once(sys, L, pt, ep, cc);
    for (int k = 0; k < max_retries && r.reason == StopReason::SolverFailed; ++k) {
        cc.steps_per_period *= 2.0;
        r = confirm_orbit_once(sys, L, pt, ep, cc);
        r.steps_per_period_used = cc.steps_per_period;
    }
    return r;
}

}  // namespace halo
