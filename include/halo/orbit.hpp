// orbit.hpp: the integration driver. It advances a state with ANY Integrator under
// the stop conditions of events.hpp and reports each accepted step to an observer.
//
// Adaptive integrators (DOPRI5): a step is accepted if err <= 1; the next h is
// h * clamp(0.9 err^(-step_exponent), 0.2, 5). Rejected steps are retried with a smaller h.
// Fixed-step integrators use cfg.h unchanged.
#pragma once

#include <algorithm>
#include <cmath>
#include <functional>
#include <type_traits>

#include <nlohmann/json.hpp>

#include "halo/concepts.hpp"
#include "halo/events.hpp"
#include "halo/hamiltonian.hpp"

namespace halo {

struct IntegrationConfig {
    double h = 0.1;                 // fixed step, or the initial step if adaptive
    double lambda_max = 1e3;        // stop after this much affine time
    long max_steps = 100'000'000;   // stop after this many accepted steps
    double h_min = 1e-12;           // adaptive: below this the orbit is stopped (stiff region)
    double h_max = 1e3;             // adaptive: step-size cap
    // Step-size controller (adaptive): h_new = h * clamp(safety * err^(-step_exponent), min_factor, max_factor)
    double safety = 0.9;
    double min_factor = 0.2;
    double max_factor = 5.0;
    double err_floor = 1e-10;       // err below this is treated as err_floor (avoids 0^(-p))
    double failed_step_factor = 0.25;  // shrink when a step fails outright (non-finite / no convergence)
};

inline IntegrationConfig integration_config_from_json(const nlohmann::json& j) {
    IntegrationConfig c;
    c.h = j.value("h", c.h);
    c.lambda_max = j.value("lambda_max", c.lambda_max);
    c.max_steps = j.value("max_steps", c.max_steps);
    c.h_min = j.value("h_min", c.h_min);
    c.h_max = j.value("h_max", c.h_max);
    c.safety = j.value("safety", c.safety);
    c.min_factor = j.value("min_factor", c.min_factor);
    c.max_factor = j.value("max_factor", c.max_factor);
    c.err_floor = j.value("err_floor", c.err_floor);
    c.failed_step_factor = j.value("failed_step_factor", c.failed_step_factor);
    return c;
}

struct OrbitResult {
    StopReason reason = StopReason::None;
    long steps = 0;      // accepted steps
    long rejected = 0;   // rejected steps (adaptive only)
    double lambda = 0.0;
    Vec8 y;              // final state
};

// observer(lambda, y, h) is called for the initial state (h = 0) and after every accepted step.
// If it returns bool, returning false stops the run with StopReason::ObserverStop.
template <class Sp, class Fl, class I, class Observer>
    requires Integrator<I>
OrbitResult integrate_orbit(const System<Sp, Fl>& sys, const I& integrator, const Vec8& y0,
                            const IntegrationConfig& cfg, const EventConfig& events,
                            Observer&& observer) {
    const auto f = [&sys](const Vec8& v) { return hamilton_flow(sys, v); };

    OrbitResult res;
    res.y = y0;
    const auto notify = [&](double lam, const Vec8& y, double hh) -> bool {
        if constexpr (std::is_same_v<std::invoke_result_t<Observer&, double, const Vec8&, double>, bool>) {
            return observer(lam, y, hh);
        } else {
            observer(lam, y, hh);
            return true;
        }
    };
    if (!notify(0.0, res.y, 0.0)) { res.reason = StopReason::ObserverStop; return res; }
    if (const StopReason r0 = check_events(sys, events, res.y); r0 != StopReason::None) {
        res.reason = r0;
        return res;
    }

    double h = cfg.h;
    while (true) {
        // Remaining affine time below h_min counts as arrived (avoids a spurious StepTooSmall).
        if (cfg.lambda_max - res.lambda < cfg.h_min) { res.reason = StopReason::MaxLambda; break; }
        if (res.steps >= cfg.max_steps) { res.reason = StopReason::MaxSteps; break; }
        const double h_try = std::min(h, cfg.lambda_max - res.lambda);

        const StepResult s = integrator.step(f, res.y, h_try);

        // A blown-up state is reported as such, not as a solver or step-size failure.
        if (!s.y.allFinite()) { res.reason = StopReason::NonFinite; break; }

        if constexpr (I::adaptive) {
            if (!s.ok || s.err > 1.0) {
                ++res.rejected;
                const double factor = s.ok ? std::max(cfg.min_factor, cfg.safety * std::pow(s.err, -I::step_exponent))
                                           : cfg.failed_step_factor;
                h = h_try * factor;
                if (h < cfg.h_min) { res.reason = StopReason::StepTooSmall; break; }
                continue;
            }
            const double grow = std::min(cfg.max_factor,
                                          std::max(cfg.min_factor,
                                                   cfg.safety * std::pow(std::max(s.err, cfg.err_floor),
                                                                         -I::step_exponent)));
            h = std::min(cfg.h_max, h_try * grow);
        } else {
            if (!s.ok) { res.reason = StopReason::SolverFailed; break; }
            h = cfg.h;
        }

        res.y = s.y;
        res.lambda += h_try;
        ++res.steps;
        if (!notify(res.lambda, res.y, h_try)) { res.reason = StopReason::ObserverStop; break; }

        if (const StopReason r = check_events(sys, events, res.y); r != StopReason::None) {
            res.reason = r;
            break;
        }
    }
    return res;
}

}  // namespace halo
