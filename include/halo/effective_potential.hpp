// effective_potential.hpp: the effective potential E_eff(r, theta) (PLAN section 1.4)
// for ANY (Spacetime, Field) pair, its gradient and Hessian (dual numbers, no hand
// derivatives), and circular-orbit / ISCO finders built on it.
//
// At fixed L and charge q, set pi_r = pi_theta = 0 and solve the mass shell
// H = -mu^2/2 for E = -p_t. With pi_phi = L - q A_phi,
//
//   D     = (g^{t phi} pi_phi)^2 - g^{tt} (g^{phi phi} pi_phi^2 + mu^2)
//   E_eff = -q A_t - (sqrt(D) - g^{t phi} pi_phi) / g^{tt}                PLAN 1.4
//
// (for Kerr-Newman -q A_t = q Q r / Sigma, the PLAN's first term). This is the
// FUTURE-DIRECTED root: p^t = +sqrt(D) > 0.  A point with D < 0 is forbidden (E_eff = NaN).
//
// Circular orbit: dE_eff/dr = dE_eff/dtheta = 0. Halo orbit: also theta != pi/2.
// Stable: the Hessian is positive definite.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <limits>
#include <optional>
#include <type_traits>

#include "halo/dual.hpp"
#include "halo/hamiltonian.hpp"
#include "halo/rootfind.hpp"

namespace halo {

// A NaN of any scalar type whose derivative parts are NaN too. (Dual(NaN) alone would carry
// derivative 0, which downstream code would read as "stationary": a forbidden cell must never
// look like a root.)
template <class Scalar> Scalar nan_like() { return Scalar(std::numeric_limits<double>::quiet_NaN()); }
template <class T> Dual<T> nan_dual() { return Dual<T>(nan_like<T>(), nan_like<T>()); }
template <> inline Dual<double> nan_like<Dual<double>>() { return nan_dual<double>(); }
template <> inline Dual<Dual<double>> nan_like<Dual<Dual<double>>>() { return nan_dual<Dual<double>>(); }

// p^t = g^{tt} pi_t + g^{t phi} pi_phi for the orbit with energy E at (r, theta): must be > 0.
// Equals +sqrt(D) by construction; recomputed independently so a wrong root choice is caught.
template <class Sp, class Fl>
double p_upper_t(const System<Sp, Fl>& sys, double L, double E, double r, double theta) {
    const std::array<double, 4> x = {0.0, r, theta, 0.0};
    const Mat4<double> gi = sys.spacetime.template g_inv<double>(x);
    const Vec4<double> A = sys.field.template A<double>(x);
    const double pi_t = -E - sys.q * A(0);
    const double pi_phi = L - sys.q * A(3);
    return gi(0, 0) * pi_t + gi(0, 3) * pi_phi;
}

// ---- E_eff and its discriminant ----------------------------------------------------------

// D of PLAN 1.4 at (r, theta) for angular momentum L.
template <class Scalar, class Sp, class Fl>
Scalar discriminant_D(const System<Sp, Fl>& sys, double L, const Scalar& r, const Scalar& theta) {
    const std::array<Scalar, 4> x = {Scalar(0.0), r, theta, Scalar(0.0)};
    const Mat4<Scalar> gi = sys.spacetime.template g_inv<Scalar>(x);
    const Vec4<Scalar> A = sys.field.template A<Scalar>(x);
    const Scalar pi_phi = Scalar(L) - Scalar(sys.q) * A(3);
    const Scalar b = gi(0, 3) * pi_phi;
    return b * b - gi(0, 0) * (gi(3, 3) * pi_phi * pi_phi + Scalar(sys.mu * sys.mu));
}

// E_eff(r, theta; L).  PLAN 1.4.  NaN where D < 0 (forbidden).
template <class Scalar, class Sp, class Fl>
Scalar E_eff(const System<Sp, Fl>& sys, double L, const Scalar& r, const Scalar& theta) {
    const std::array<Scalar, 4> x = {Scalar(0.0), r, theta, Scalar(0.0)};
    const Mat4<Scalar> gi = sys.spacetime.template g_inv<Scalar>(x);
    const Vec4<Scalar> A = sys.field.template A<Scalar>(x);
    const Scalar pi_phi = Scalar(L) - Scalar(sys.q) * A(3);
    const Scalar b = gi(0, 3) * pi_phi;
    const Scalar D = b * b - gi(0, 0) * (gi(3, 3) * pi_phi * pi_phi + Scalar(sys.mu * sys.mu));
    if (!(D >= Scalar(0.0))) return nan_like<Scalar>();  // forbidden (also catches NaN)
    using std::sqrt;
    const Scalar sqrtD = sqrt(D);
    const Scalar E = -Scalar(sys.q) * A(0) - (sqrtD - b) / gi(0, 0);
    if constexpr (std::is_same_v<Scalar, double>) {
        // PLAN 1.4: the future-directed root must have p^t > 0 (checked independently, debug builds).
        assert(sqrtD == 0.0 || p_upper_t(sys, L, E, r, theta) > 0.0);
    }
    return E;
}

// ---- Gradient and Hessian (PLAN 1.4, M5) ---------------------------------------------------

struct EffGradient { double r = 0, theta = 0; };
struct EffHessian { double rr = 0, rtheta = 0, thetatheta = 0; };

template <class Sp, class Fl>
EffGradient gradient_E_eff(const System<Sp, Fl>& sys, double L, double r, double theta) {
    using D1 = Dual<double>;
    EffGradient g;
    g.r = E_eff<D1>(sys, L, variable(r), D1(theta)).d;
    g.theta = E_eff<D1>(sys, L, D1(r), variable(theta)).d;
    return g;  // NaN in forbidden cells (nan_like carries NaN derivatives)
}

// Second derivatives: diagonal with variable2, mixed with seed_inner/seed_outer (docs/explain/dual.md).
template <class Sp, class Fl>
EffHessian hessian_E_eff(const System<Sp, Fl>& sys, double L, double r, double theta) {
    using D2 = Dual<Dual<double>>;
    EffHessian h;
    h.rr = E_eff<D2>(sys, L, variable2(r), D2(theta)).d.d;
    h.thetatheta = E_eff<D2>(sys, L, D2(r), variable2(theta)).d.d;
    h.rtheta = E_eff<D2>(sys, L, seed_inner(r), seed_outer(theta)).d.d;
    return h;
}

// Positive definite 2x2 (a local minimum)?  Sylvester: h_rr > 0 and det > 0.
inline bool is_minimum(const EffHessian& h) {
    return h.rr > 0.0 && h.rr * h.thetatheta - h.rtheta * h.rtheta > 0.0;
}

// ---- Equatorial circular orbits and the ISCO -----------------------------------------------

struct CircularOrbit {
    double r = 0, L = 0, E = 0;
    double d2E_dr2 = 0;  // > 0: radially stable
};

// Search limits (no magic numbers: callers may override).
struct CircularSearch {
    double L_max = 40.0;   // |L| scanned up to this
    int L_steps = 400;     // scan resolution in L
    double r_lo = 1.5;     // ISCO scan: smallest r
    double r_hi = 30.0;    // ISCO scan: largest r
    double r_step = 0.01;  // ISCO scan step
    double L_start = 1e-6;     // first L of the scan (just off zero)
    double isco_tol = 1e-13;   // bisection tolerance on r for the ISCO
};

// The circular equatorial orbit at radius r with sign(L) = direction (+1 prograde, -1 retro):
// the L at which dE_eff/dr = 0 at theta = pi/2. nullopt if none in the scan range.
template <class Sp, class Fl>
std::optional<CircularOrbit> equatorial_circular_orbit(const System<Sp, Fl>& sys, double r, int direction,
                                                       const CircularSearch& s = {}) {
    const double half_pi = 1.5707963267948966;
    const auto dEdr = [&](double L) { return gradient_E_eff(sys, L, r, half_pi).r; };
    double prev_L = direction * s.L_start, prev = dEdr(prev_L);
    for (int i = 1; i <= s.L_steps; ++i) {
        const double L = direction * s.L_max * i / s.L_steps;
        const double cur = dEdr(L);
        if (!std::isnan(prev) && !std::isnan(cur) && (prev > 0.0) != (cur > 0.0)) {
            const auto root = bisect(dEdr, prev_L, L);
            if (!root) return std::nullopt;
            CircularOrbit c;
            c.r = r;
            c.L = *root;
            c.E = E_eff<double>(sys, c.L, r, half_pi);
            c.d2E_dr2 = hessian_E_eff(sys, c.L, r, half_pi).rr;
            return c;
        }
        prev_L = L;
        prev = cur;
    }
    return std::nullopt;
}

// The ISCO: the outermost radius where the circular orbit stops being radially stable,
// found by scanning r downward from r_hi until d2E_eff/dr2 changes sign, then bisection.
template <class Sp, class Fl>
std::optional<CircularOrbit> find_isco(const System<Sp, Fl>& sys, int direction, const CircularSearch& s = {}) {
    const auto stability = [&](double r) -> double {
        const auto c = equatorial_circular_orbit(sys, r, direction, s);
        return c ? c->d2E_dr2 : std::numeric_limits<double>::quiet_NaN();
    };
    double r_prev = s.r_hi, f_prev = stability(r_prev);
    for (double r = s.r_hi - s.r_step; r >= s.r_lo; r -= s.r_step) {
        const double f = stability(r);
        if (std::isnan(f)) break;  // circular orbits cease to exist
        if (!std::isnan(f_prev) && f_prev > 0.0 && f <= 0.0) {
            const auto root = bisect(stability, r, r_prev, s.isco_tol);
            if (!root) return std::nullopt;
            return equatorial_circular_orbit(sys, *root, direction, s);
        }
        r_prev = r;
        f_prev = f;
    }
    return std::nullopt;
}

}  // namespace halo
