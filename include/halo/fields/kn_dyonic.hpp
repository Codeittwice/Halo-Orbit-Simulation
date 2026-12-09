// kn_dyonic.hpp: four-potential of the dyonic Kerr-Newman hole (PLAN M6c):
//   A = -(Q r / Sigma)(dt - a sin^2 th dphi) - (P cos th / Sigma)(a dt - (r^2 + a^2) dphi)
//   A_t   = -(Q r + P a cos th) / Sigma
//   A_phi =  (Q r a sin^2 th + P (r^2 + a^2) cos th) / Sigma
// The cos(theta) terms break the theta -> pi - theta symmetry of the field (P != 0).
// P is read from the same block as a and Q (inherit_params), so there is one source of truth.
#pragma once

#include <array>
#include <string_view>
#include <vector>

#include <nlohmann/json.hpp>

#include "halo/concepts.hpp"
#include "halo/units.hpp"

namespace halo {

class KNDyonic {
public:
    explicit KNDyonic(SpacetimeParams p = {}, double P = 0.0) : p_(p), P_(P) {}

    std::string_view name() const { return "kn_dyonic"; }

    static KNDyonic from_json(const nlohmann::json& j) {
        return KNDyonic(spacetime_params_from_json(j), j.value("P", 0.0));
    }

    static std::vector<nlohmann::json> example_configs() {
        return {nlohmann::json{{"a", 0.5}, {"Q", 0.3}, {"P", 0.2}},
                nlohmann::json{{"a", 0.0}, {"Q", 0.0}, {"P", 0.6}},
                nlohmann::json{{"a", 0.8}, {"Q", 0.4}, {"P", 0.5}}};
    }

    template <class Scalar>
    Vec4<Scalar> A(const std::array<Scalar, 4>& x) const {
        using std::cos;
        using std::sin;
        const Scalar& r = x[1];
        const Scalar& theta = x[2];
        const Scalar a = Scalar(p_.a), Q = Scalar(p_.Q), P = Scalar(P_);
        const Scalar c = cos(theta), s = sin(theta);
        const Scalar sigma = r * r + a * a * c * c;
        Vec4<Scalar> A = Vec4<Scalar>::Zero();
        A(0) = -(Q * r + P * a * c) / sigma;
        A(3) = (Q * r * a * s * s + P * (r * r + a * a) * c) / sigma;
        return A;
    }

private:
    SpacetimeParams p_;
    double P_;
};

}  // namespace halo
