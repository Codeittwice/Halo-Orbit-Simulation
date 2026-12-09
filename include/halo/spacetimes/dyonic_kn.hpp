// dyonic_kn.hpp: dyonic Kerr-Newman metric (electric Q and magnetic P charge), M6c extension demo.
//
// Same form as Kerr-Newman with Delta = r^2 - 2 M r + a^2 + Q^2 + P^2 (PLAN M6c): the metric depends on
// Q and P only through Q^2 + P^2, so this class wraps KerrNewman with Q_eff = sqrt(Q^2 + P^2).
// Added WITHOUT touching any core file: this header, kn_dyonic.hpp and two registry lines.
// No Carter constant is offered (has_carter = false): the checks that need it are skipped by
// `if constexpr`, the numerical checks (H, E, L, force balance) still apply.
#pragma once

#include <cmath>
#include <string_view>
#include <vector>

#include <nlohmann/json.hpp>

#include "halo/concepts.hpp"
#include "halo/spacetimes/kerr_newman.hpp"
#include "halo/units.hpp"

namespace halo {

class DyonicKN {
public:
    static constexpr bool has_equatorial_symmetry = true;  // the METRIC is symmetric; the dyonic FIELD is not
    static constexpr bool has_carter = false;

    explicit DyonicKN(SpacetimeParams p = {}, double P = 0.0)
        : p_(p), P_(P), kn_(SpacetimeParams{p.M, p.a, std::sqrt(p.Q * p.Q + P * P)}) {}

    std::string_view name() const { return "dyonic_kn"; }

    // Config block: {"type":"dyonic_kn", "a"|"a2", "Q"|"Q2", "P"|"P2", "M"}. P is read as plain value (sign irrelevant here).
    static DyonicKN from_json(const nlohmann::json& j) {
        return DyonicKN(spacetime_params_from_json(j), j.value("P", 0.0));
    }

    static std::vector<nlohmann::json> example_configs() {
        return {nlohmann::json{{"a", 0.5}, {"Q", 0.3}, {"P", 0.2}},
                nlohmann::json{{"a", 0.0}, {"Q", 0.0}, {"P", 0.6}},
                nlohmann::json{{"a", 0.8}, {"Q", 0.4}, {"P", 0.5}},   // naked
                nlohmann::json{{"a", 0.3}, {"Q", 0.0}, {"P", 0.0}}};  // Kerr
    }

    double P() const { return P_; }

    template <class Scalar>
    Mat4<Scalar> g(const std::array<Scalar, 4>& x) const { return kn_.template g<Scalar>(x); }
    template <class Scalar>
    Mat4<Scalar> g_inv(const std::array<Scalar, 4>& x) const { return kn_.template g_inv<Scalar>(x); }

private:
    SpacetimeParams p_;
    double P_;
    KerrNewman kn_;
};

}  // namespace halo
