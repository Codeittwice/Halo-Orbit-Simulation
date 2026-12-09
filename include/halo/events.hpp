// events.hpp: stop conditions for an orbit (PLAN section 3.3).
//
//   Ring     : Sigma < eps_ring           (the ring singularity r = 0, theta = pi/2)
//   Axis     : sin(theta) < eps_axis      (the coordinates break down on the axis)
//   Escape   : r > r_escape
//   NegativeR: r < 0                      (the r < 0 sheet is disallowed until M9: stop and flag)
//   NonFinite: any NaN or inf in the state
// The driver (orbit.hpp) adds MaxLambda, MaxSteps, StepTooSmall and SolverFailed.
// The orbit is stopped rather than pushed through: near the ring the step size
// collapses (stiffness) and near the axis the 1/sin^2(theta) terms blow up.
#pragma once

#include <cmath>
#include <string_view>

#include "halo/hamiltonian.hpp"

namespace halo {

enum class StopReason {
    None,
    MaxLambda,
    MaxSteps,
    Ring,
    Axis,
    Escape,
    NegativeR,
    NonFinite,
    StepTooSmall,
    SolverFailed,
    ObserverStop  // the observer returned false (e.g. an orbit has clearly diverged)
};

inline std::string_view to_string(StopReason r) {
    switch (r) {
        case StopReason::None: return "none";
        case StopReason::MaxLambda: return "max_lambda";
        case StopReason::MaxSteps: return "max_steps";
        case StopReason::Ring: return "ring";
        case StopReason::Axis: return "axis";
        case StopReason::Escape: return "escape";
        case StopReason::NegativeR: return "negative_r";
        case StopReason::NonFinite: return "non_finite";
        case StopReason::StepTooSmall: return "step_too_small";
        case StopReason::SolverFailed: return "solver_failed";
        case StopReason::ObserverStop: return "observer_stop";
    }
    return "unknown";
}

// Thresholds (config block "events"; defaults documented here, PLAN section 6).
struct EventConfig {
    double eps_ring = 1e-6;
    double eps_axis = 1e-4;
    double r_escape = 1e3;
};

inline EventConfig event_config_from_json(const nlohmann::json& j) {
    EventConfig e;
    e.eps_ring = j.value("eps_ring", e.eps_ring);
    e.eps_axis = j.value("eps_axis", e.eps_axis);
    e.r_escape = j.value("r_escape", e.r_escape);
    return e;
}

// Check the stop conditions at a state; StopReason::None means keep going.
// The ring test uses Sigma, available only for models that provide it.
template <class Sp, class Fl>
StopReason check_events(const System<Sp, Fl>& sys, const EventConfig& cfg, const Vec8& y) {
    if (!y.allFinite()) return StopReason::NonFinite;
    const double r = y(1), theta = y(2);
    if (r < 0.0) return StopReason::NegativeR;
    if (r > cfg.r_escape) return StopReason::Escape;
    if (std::abs(std::sin(theta)) < cfg.eps_axis) return StopReason::Axis;
    if constexpr (requires(const Sp& sp) { sp.template Sigma<double>(1.0, 1.0); }) {
        if (sys.spacetime.template Sigma<double>(r, theta) < cfg.eps_ring) return StopReason::Ring;
    }
    return StopReason::None;
}

}  // namespace halo
