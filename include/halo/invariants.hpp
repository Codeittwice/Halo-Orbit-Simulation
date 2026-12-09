// invariants.hpp: conserved quantities along an orbit, PLAN section 1.3.
//
//   E = -p_t,  L = p_phi,  H (= -mu^2/2 on shell)  : always available
//   K (Carter constant), and R(r), Theta(theta)    : only if the spacetime is separable
//                                                    (declares has_carter = true)
//
// R and Theta are used only as CHECKS (the integrators never see them).
#pragma once

#include <cmath>
#include <limits>

#include "halo/hamiltonian.hpp"

namespace halo {

struct Invariants {
    double H = 0.0;
    double E = 0.0;
    double L = 0.0;
    double K = std::numeric_limits<double>::quiet_NaN();  // NaN if the model has no Carter constant
};

template <class Sp, class Fl>
Invariants invariants(const System<Sp, Fl>& sys, const Vec8& y) {
    const State<double> s = unpack(y);
    Invariants inv;
    inv.H = hamiltonian<double>(sys, s.x, s.p);
    inv.E = -s.p[0];
    inv.L = s.p[3];
    if constexpr (HasCarter<Sp>) {
        const Vec4<double> pi = kinetic_momentum<double>(sys, s.x, s.p);
        inv.K = sys.spacetime.template K<double>(s.x[2], pi(2), inv.E, inv.L, sys.mu);
    }
    return inv;
}

// R(r) and Theta(theta) for the given E, L, K (NaN if the model has no Carter separation).
template <class Sp, class Fl>
double carter_R(const System<Sp, Fl>& sys, double r, const Invariants& inv) {
    if constexpr (HasCarter<Sp>) {
        return sys.spacetime.template R<double>(r, inv.E, inv.L, inv.K, sys.q, sys.mu);
    } else {
        return std::numeric_limits<double>::quiet_NaN();
    }
}

template <class Sp, class Fl>
double carter_Theta(const System<Sp, Fl>& sys, double theta, const Invariants& inv) {
    if constexpr (HasCarter<Sp>) {
        return sys.spacetime.template Theta<double>(theta, inv.E, inv.L, inv.K, sys.mu);
    } else {
        return std::numeric_limits<double>::quiet_NaN();
    }
}

// Radial residual (Delta p_r)^2 - R(r), with Sigma dr/dlambda = Delta p_r for Kerr-Newman. It
// vanishes on every true orbit, so it checks R against the Hamiltonian (an independent
// route: R uses E, L, K; the flow uses g^{mu nu}). NOT done for Theta: K is defined from
// p_theta, so p_theta^2 - Theta is zero by construction. Theta is checked instead through
// Theta >= 0 along orbits (it is p_theta^2) and its roots at turning points.
template <class Sp, class Fl>
double radial_residual(const System<Sp, Fl>& sys, const Vec8& y) {
    if constexpr (HasCarter<Sp> && requires(const Sp& sp) { sp.template Delta<double>(1.0); }) {
        const State<double> s = unpack(y);
        const Invariants inv = invariants(sys, y);
        const double dpr = sys.spacetime.template Delta<double>(s.x[1]) * s.p[1];
        return dpr * dpr - carter_R(sys, s.x[1], inv);
    } else {
        return std::numeric_limits<double>::quiet_NaN();
    }
}

}  // namespace halo
