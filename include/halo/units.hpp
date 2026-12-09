// units.hpp: parameter structs and THE ONE place where convention knowledge
// lives (PLAN section 1.1 and section 6).
//
// Internal convention: geometrised Gaussian units G = c = M = 1, lengths in
// units of M, particle mass mu = 1, specific charge qt = q/mu, spin a and
// charge Q as plain numbers (not squared).
//
// Every config -> internal conversion goes through the functions below. Never
// convert inline anywhere else.
#pragma once

#include <cmath>
#include <stdexcept>
#include <string>

#include <nlohmann/json.hpp>

namespace halo {

// Spacetime parameters in internal units (PLAN section 1.2).
struct SpacetimeParams {
    double M = 1.0;
    double a = 0.0;  // spin parameter
    double Q = 0.0;  // electric charge of the hole
};

// Test-particle parameters in internal units (PLAN section 1.1).
struct ParticleParams {
    double qt = 0.0;  // specific charge q / mu
    double L = 0.0;   // angular momentum p_phi
    double mu = 1.0;  // rest mass
};

namespace detail {

// Accept the "internal" convention; refuse everything else loudly.
// "kovar2008" is a gate: it stays closed until docs/conventions.md is filled
// in by the user (PLAN section 1.1, gate before M5).
inline void require_internal_convention(const nlohmann::json& j) {
    const std::string convention = j.value("convention", std::string("internal"));
    if (convention == "internal") return;
    if (convention == "kovar2008") {
        throw std::runtime_error(
            "convention 'kovar2008' is not implemented yet: fill in docs/conventions.md "
            "(PLAN section 1.1 gate before M5) and then implement it in units.hpp");
    }
    throw std::runtime_error("unknown convention '" + convention + "'");
}

// Read a quantity given either directly ("a") or squared ("a2"), never both.
// Squared input is taken as the non-negative root. Absent: returns fallback.
inline double read_plain_or_squared(const nlohmann::json& j, const char* plain,
                                    const char* squared, double fallback) {
    const bool has_plain = j.contains(plain);
    const bool has_squared = j.contains(squared);
    if (has_plain && has_squared) {
        throw std::runtime_error(std::string("give either '") + plain + "' or '" + squared +
                                 "', not both");
    }
    if (has_plain) return j.at(plain).get<double>();
    if (has_squared) {
        const double v2 = j.at(squared).get<double>();
        if (v2 < 0.0) throw std::runtime_error(std::string("'") + squared + "' must be >= 0");
        return std::sqrt(v2);
    }
    return fallback;
}

}  // namespace detail

// Config block {"M":1, "a" or "a2", "Q" or "Q2", "convention":"internal"}
// -> internal parameters. Absent a, Q default to 0 (documented, not silent
// guessing: a = Q = 0 is Schwarzschild).
inline SpacetimeParams spacetime_params_from_json(const nlohmann::json& j) {
    detail::require_internal_convention(j);
    SpacetimeParams p;
    p.M = j.value("M", 1.0);
    if (!(p.M > 0.0)) throw std::runtime_error("'M' must be > 0");
    p.a = detail::read_plain_or_squared(j, "a", "a2", 0.0);
    p.Q = detail::read_plain_or_squared(j, "Q", "Q2", 0.0);
    return p;
}

// Config block {"qt", "L", "mu", "convention"} -> internal particle parameters.
inline ParticleParams particle_params_from_json(const nlohmann::json& j) {
    detail::require_internal_convention(j);
    ParticleParams p;
    p.qt = j.value("qt", 0.0);
    p.L = j.value("L", 0.0);
    p.mu = j.value("mu", 1.0);
    if (!(p.mu > 0.0)) throw std::runtime_error("'mu' must be > 0");
    return p;
}

// Naked singularity: a^2 + Q^2 > M^2 (PLAN section 0). No horizons.
inline bool is_naked_singularity(const SpacetimeParams& p) {
    return p.a * p.a + p.Q * p.Q > p.M * p.M;
}

}  // namespace halo
