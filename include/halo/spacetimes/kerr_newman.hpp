// kerr_newman.hpp: the Kerr-Newman metric in Boyer-Lindquist coordinates
// (t, r, theta, phi), signature (-,+,+,+), PLAN section 1.2.
//
//   Sigma = r^2 + a^2 cos^2(theta)
//   Delta = r^2 - 2 M r + a^2 + Q^2
//
// Every function is templated on `Scalar` so the same code runs with double
// and with dual numbers (PLAN section 3.2). Coordinates come in as
// std::array<Scalar,4>; the parameters (M, a, Q) are plain doubles.
#pragma once

#include <array>
#include <cmath>
#include <string_view>
#include <vector>

#include <nlohmann/json.hpp>

#include "halo/concepts.hpp"
#include "halo/units.hpp"

namespace halo {

class KerrNewman {
public:
    static constexpr bool has_equatorial_symmetry = true;  // theta -> pi - theta
    static constexpr bool has_carter = true;               // K, R, Theta below (PLAN section 1.3)

    explicit KerrNewman(SpacetimeParams p = {}) : p_(p) {}

    std::string_view name() const { return "kerr_newman"; }

    // Config block: {"type":"kerr_newman", "a" or "a2", "Q" or "Q2", ...}.
    static KerrNewman from_json(const nlohmann::json& j) {
        return KerrNewman(spacetime_params_from_json(j));
    }

    // Parameter sets used by the generic test suite (tests/test_spacetime_generic.cpp):
    // black hole, extremal-ish, naked singularity, Kerr, Reissner-Nordstrom, Schwarzschild.
    static std::vector<nlohmann::json> example_configs() {
        return {nlohmann::json{{"a", 0.5}, {"Q", 0.3}},   // black hole
                nlohmann::json{{"a", 0.8}, {"Q", 0.7}},   // naked
                nlohmann::json{{"a", 1.5}, {"Q", 0.0}},   // naked Kerr
                nlohmann::json{{"a", 0.0}, {"Q", 0.6}},   // Reissner-Nordstrom
                nlohmann::json{{"a", 0.0}, {"Q", 0.0}}};  // Schwarzschild
    }

    const SpacetimeParams& params() const { return p_; }
    bool is_naked() const { return is_naked_singularity(p_); }

    // Outer horizon radius r_+ = M + sqrt(M^2 - a^2 - Q^2); NaN for a naked singularity.
    double r_plus() const {
        const double disc = p_.M * p_.M - p_.a * p_.a - p_.Q * p_.Q;
        return disc < 0.0 ? std::nan("") : p_.M + std::sqrt(disc);
    }

    // PLAN section 1.2: Sigma = r^2 + a^2 cos^2(theta).
    template <class Scalar>
    Scalar Sigma(const Scalar& r, const Scalar& theta) const {
        using std::cos;
        const Scalar c = cos(theta);
        return r * r + Scalar(p_.a * p_.a) * c * c;
    }

    // PLAN section 1.2: Delta = r^2 - 2 M r + a^2 + Q^2.
    template <class Scalar>
    Scalar Delta(const Scalar& r) const {
        return r * r - Scalar(2.0 * p_.M) * r + Scalar(p_.a * p_.a + p_.Q * p_.Q);
    }

    // ---- Carter separation (PLAN section 1.3). Used ONLY as checks, never inside an
    // integrator. Implemented exactly as written in the PLAN; the user derives them
    // independently (gate, M3). E = -p_t, L = p_phi, K = Carter constant.

    // K = pi_theta^2 + (a E sin(theta) - L / sin(theta))^2 + mu^2 a^2 cos^2(theta).
    template <class Scalar>
    Scalar K(const Scalar& theta, const Scalar& pi_theta, const Scalar& E, const Scalar& L,
             double mu) const {
        using std::cos;
        using std::sin;
        const Scalar s = sin(theta), c = cos(theta);
        const Scalar w = Scalar(p_.a) * E * s - L / s;
        return pi_theta * pi_theta + w * w + Scalar(mu * mu * p_.a * p_.a) * c * c;
    }

    // R(r) = [(r^2 + a^2) E - a L - q Q r]^2 - Delta (mu^2 r^2 + K).  Sigma dr/dlambda = +-sqrt(R).
    template <class Scalar>
    Scalar R(const Scalar& r, const Scalar& E, const Scalar& L, const Scalar& K, double q,
             double mu) const {
        const Scalar w = (r * r + Scalar(p_.a * p_.a)) * E - Scalar(p_.a) * L - Scalar(q * p_.Q) * r;
        return w * w - Delta(r) * (Scalar(mu * mu) * r * r + K);
    }

    // Theta(theta) = K - mu^2 a^2 cos^2(theta) - (a E sin(theta) - L / sin(theta))^2.
    // Sigma dtheta/dlambda = +-sqrt(Theta).
    template <class Scalar>
    Scalar Theta(const Scalar& theta, const Scalar& E, const Scalar& L, const Scalar& K,
                 double mu) const {
        using std::cos;
        using std::sin;
        const Scalar s = sin(theta), c = cos(theta);
        const Scalar w = Scalar(p_.a) * E * s - L / s;
        return K - Scalar(mu * mu * p_.a * p_.a) * c * c - w * w;
    }

    // Covariant metric g_{mu nu}, PLAN section 1.2.
    template <class Scalar>
    Mat4<Scalar> g(const std::array<Scalar, 4>& x) const {
        using std::sin;
        const Scalar& r = x[1];
        const Scalar& theta = x[2];
        const Scalar a = Scalar(p_.a);
        const Scalar two_Mr_minus_Q2 = Scalar(2.0 * p_.M) * r - Scalar(p_.Q * p_.Q);
        const Scalar s = sin(theta);
        const Scalar sin2 = s * s;
        const Scalar sigma = Sigma(r, theta);
        const Scalar delta = Delta(r);
        const Scalar r2_plus_a2 = r * r + a * a;

        Mat4<Scalar> m = Mat4<Scalar>::Zero();
        m(0, 0) = -(Scalar(1.0) - two_Mr_minus_Q2 / sigma);                       // g_tt
        m(0, 3) = m(3, 0) = -(a * sin2 * two_Mr_minus_Q2) / sigma;                // g_t phi
        m(3, 3) = (r2_plus_a2 * r2_plus_a2 - delta * a * a * sin2) * sin2 / sigma;  // g_phi phi
        m(1, 1) = sigma / delta;                                                  // g_rr
        m(2, 2) = sigma;                                                          // g_theta theta
        return m;
    }

    // Inverse metric g^{mu nu}, PLAN section 1.2.
    template <class Scalar>
    Mat4<Scalar> g_inv(const std::array<Scalar, 4>& x) const {
        using std::sin;
        const Scalar& r = x[1];
        const Scalar& theta = x[2];
        const Scalar a = Scalar(p_.a);
        const Scalar two_Mr_minus_Q2 = Scalar(2.0 * p_.M) * r - Scalar(p_.Q * p_.Q);
        const Scalar s = sin(theta);
        const Scalar sin2 = s * s;
        const Scalar sigma = Sigma(r, theta);
        const Scalar delta = Delta(r);
        const Scalar r2_plus_a2 = r * r + a * a;
        const Scalar sigma_delta = sigma * delta;

        Mat4<Scalar> m = Mat4<Scalar>::Zero();
        m(0, 0) = -(r2_plus_a2 * r2_plus_a2 - delta * a * a * sin2) / sigma_delta;  // g^tt
        m(0, 3) = m(3, 0) = -(a * two_Mr_minus_Q2) / sigma_delta;                   // g^t phi
        m(3, 3) = (delta - a * a * sin2) / (sigma_delta * sin2);                    // g^phi phi
        m(1, 1) = delta / sigma;                                                    // g^rr
        m(2, 2) = Scalar(1.0) / sigma;                                              // g^theta theta
        return m;
    }

private:
    SpacetimeParams p_;
};

}  // namespace halo
