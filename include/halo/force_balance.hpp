// force_balance.hpp: pointwise circular-orbit force balance (PLAN section 4b), a second method that
// is independent of E_eff, K, R and Theta.
//
// Circular orbit at (r, theta) with omega = dphi/dt:  u^mu = u^t (1, 0, 0, omega),
//   G(omega) = g_tt + 2 omega g_tphi + omega^2 g_phiphi = -1/(u^t)^2   (timelike iff G < 0)
//   A_i = 1/2 (u^t)^2 d_i G + qt F_{i nu} u^nu = 0,  i in {r, theta},   F_{i nu} = d_i A_nu
// (stationary, axisymmetric: F_{i nu} u^nu = u^t (d_i A_t + omega d_i A_phi)).
// Derivation of the sign: du_i/dtau = 1/2 d_i g_{ab} u^a u^b + qt F_{i nu} u^nu; a circular orbit has
// u_r = u_theta = const, so both right-hand sides vanish. This matches H = 1/2 g^{mn} pi_m pi_n,
// pi = p - q A (PLAN 1.3). The Lorentz sign is a user gate (PLAN 4b); the test with a static charge in
// Reissner-Nordstrom (like charges repel) checks it against physics.
#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include "halo/concepts.hpp"
#include "halo/dual.hpp"
#include "halo/hamiltonian.hpp"
#include "halo/rootfind.hpp"

namespace halo {

struct BalanceTerms {
    double G = 0, ut = std::numeric_limits<double>::quiet_NaN();
    bool timelike = false;
    double grav_r = 0, lorentz_r = 0, grav_theta = 0, lorentz_theta = 0;  // the two parts of A_i
    double A_r() const { return grav_r + lorentz_r; }
    double A_theta() const { return grav_theta + lorentz_theta; }
};

// Pieces of A_i that do not depend on the charge: gravity part (without qt) and dA_nu u^nu / u^t.
struct BalanceGeometry {
    double G = 0, dG_r = 0, dG_theta = 0;      // G and its derivatives
    double dAu_r = 0, dAu_theta = 0;           // d_i A_t + omega d_i A_phi
};

template <class Sp, class Fl>
BalanceGeometry balance_geometry(const Sp& sp, const Fl& fl, double r, double theta, double omega) {
    using D = Dual<double>;
    const auto eval = [&](D rr, D th) {
        const std::array<D, 4> x = {D(0.0), rr, th, D(0.0)};
        const Mat4<D> g = sp.template g<D>(x);
        const Vec4<D> A = fl.template A<D>(x);
        const D w(omega);
        return std::array<D, 2>{g(0, 0) + 2.0 * w * g(0, 3) + w * w * g(3, 3), A(0) + w * A(3)};
    };
    const auto dr = eval(variable(r), D(theta));
    const auto dth = eval(D(r), variable(theta));
    BalanceGeometry b;
    b.G = dr[0].v;
    b.dG_r = dr[0].d;
    b.dG_theta = dth[0].d;
    b.dAu_r = dr[1].d;
    b.dAu_theta = dth[1].d;
    return b;
}

// PLAN 4b: A_r, A_theta split into gravity and Lorentz parts for a given omega and charge-to-mass qt.
template <class Sp, class Fl>
BalanceTerms balance_terms(const Sp& sp, const Fl& fl, double r, double theta, double omega, double qt) {
    const BalanceGeometry b = balance_geometry(sp, fl, r, theta, omega);
    BalanceTerms t;
    t.G = b.G;
    t.timelike = b.G < 0.0;
    if (!t.timelike) return t;
    t.ut = 1.0 / std::sqrt(-b.G);
    t.grav_r = 0.5 * t.ut * t.ut * b.dG_r;
    t.grav_theta = 0.5 * t.ut * t.ut * b.dG_theta;
    t.lorentz_r = qt * t.ut * b.dAu_r;
    t.lorentz_theta = qt * t.ut * b.dAu_theta;
    return t;
}

struct BalanceSolution {
    double omega = 0, qt = 0, ut = 0;
};

struct BalanceSearch {
    double omega_max = 50.0;   // |omega| scanned (coordinate angular velocity, units 1/M)
    int omega_steps = 4000;    // scan resolution; roots are refined by bisection
    double denom_tol = 1e-12;  // |d_i A_nu u^nu| below this cannot be solved for qt
};

// Mode A building block: at fixed (r, theta) find all (omega, qt) with A_r = A_theta = 0.
// A_i = 0 is linear in qt:  qt = -(1/2) u^t d_i G / (d_i A_nu u^nu). Equating the r and theta
// versions gives the omega equation  f(omega) = d_r G * dAu_theta - d_theta G * dAu_r = 0.
template <class Sp, class Fl>
std::vector<BalanceSolution> solve_balance(const Sp& sp, const Fl& fl, double r, double theta,
                                           const BalanceSearch& cfg = {}) {
    const auto f = [&](double w) {
        const BalanceGeometry b = balance_geometry(sp, fl, r, theta, w);
        return b.dG_r * b.dAu_theta - b.dG_theta * b.dAu_r;
    };
    const auto timelike = [&](double w) { return balance_geometry(sp, fl, r, theta, w).G < 0.0; };
    std::vector<BalanceSolution> out;
    const double dw = 2.0 * cfg.omega_max / cfg.omega_steps;
    double w0 = -cfg.omega_max, f0 = f(w0);
    for (int k = 1; k <= cfg.omega_steps; ++k) {
        const double w1 = -cfg.omega_max + k * dw, f1 = f(w1);
        if (std::isfinite(f0) && std::isfinite(f1) && f0 * f1 <= 0.0 && (f0 != 0.0 || f1 != 0.0)) {
            const auto root = bisect(f, w0, w1, 1e-14);
            const double w = root.value_or(std::numeric_limits<double>::quiet_NaN());
            if (root && timelike(w)) {
                const BalanceGeometry b = balance_geometry(sp, fl, r, theta, w);
                const double ut = 1.0 / std::sqrt(-b.G);
                const bool use_r = std::abs(b.dAu_r) >= std::abs(b.dAu_theta);
                const double den = use_r ? b.dAu_r : b.dAu_theta;
                if (std::abs(den) > cfg.denom_tol) {
                    const double dG = use_r ? b.dG_r : b.dG_theta;
                    out.push_back({w, -0.5 * ut * dG / den, ut});
                }
            }
        }
        w0 = w1;
        f0 = f1;
    }
    return out;
}

// omega = dphi/dt of the orbit with conserved E and L at (r, theta): u^phi / u^t from the momenta.
template <class Sp, class Fl>
double omega_from_E_L(const System<Sp, Fl>& sys, double L, double E, double r, double theta) {
    const std::array<double, 4> x = {0.0, r, theta, 0.0};
    const Mat4<double> gi = sys.spacetime.template g_inv<double>(x);
    const Vec4<double> A = sys.field.template A<double>(x);
    const double pi_t = -E - sys.q * A(0), pi_phi = L - sys.q * A(3);
    return (gi(3, 0) * pi_t + gi(3, 3) * pi_phi) / (gi(0, 0) * pi_t + gi(0, 3) * pi_phi);
}

}  // namespace halo
