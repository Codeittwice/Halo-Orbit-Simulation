// kn_charge.hpp: electromagnetic four-potential of the Kerr-Newman hole,
// PLAN section 1.2:
//
//   A_mu dx^mu = -(Q r / Sigma) (dt - a sin^2(theta) dphi)
//   => A_t = -Q r / Sigma,   A_phi = Q r a sin^2(theta) / Sigma
//
// The field is a separate object from the metric (PLAN section 2b), but it
// needs the same a and Q. It reads them from the SAME config block as the
// spacetime (see inherit_params in registry.hpp), so there is one source of
// truth for the numbers.
#pragma once

#include <array>
#include <string_view>
#include <vector>

#include <nlohmann/json.hpp>

#include "halo/concepts.hpp"
#include "halo/units.hpp"

namespace halo {

class KNCharge {
public:
    explicit KNCharge(SpacetimeParams p = {}) : p_(p) {}

    std::string_view name() const { return "kn_charge"; }

    static KNCharge from_json(const nlohmann::json& j) {
        return KNCharge(spacetime_params_from_json(j));
    }

    // Same parameter sets as the spacetime examples, so any field/metric pair is tested.
    static std::vector<nlohmann::json> example_configs() {
        return {nlohmann::json{{"a", 0.5}, {"Q", 0.3}},
                nlohmann::json{{"a", 0.8}, {"Q", 0.7}},
                nlohmann::json{{"a", 0.0}, {"Q", 0.6}}};
    }

    // Covector A_mu = (A_t, A_r, A_theta, A_phi), PLAN section 1.2.
    template <class Scalar>
    Vec4<Scalar> A(const std::array<Scalar, 4>& x) const {
        using std::cos;
        using std::sin;
        const Scalar& r = x[1];
        const Scalar& theta = x[2];
        const Scalar a = Scalar(p_.a);
        const Scalar Q = Scalar(p_.Q);
        const Scalar c = cos(theta);
        const Scalar s = sin(theta);
        const Scalar sigma = r * r + a * a * c * c;  // same Sigma as kerr_newman.hpp

        Vec4<Scalar> A = Vec4<Scalar>::Zero();
        A(0) = -(Q * r) / sigma;           // A_t
        A(3) = (Q * r * a * s * s) / sigma;  // A_phi
        return A;
    }

private:
    SpacetimeParams p_;
};

}  // namespace halo
