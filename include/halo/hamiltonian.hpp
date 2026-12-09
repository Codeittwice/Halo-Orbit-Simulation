// hamiltonian.hpp: the generic Hamiltonian of a charged test particle in ANY
// (Spacetime, Field) pair, PLAN section 1.3.
//
//   H(x, p) = 1/2 g^{mu nu}(x) pi_mu pi_nu,    pi_mu = p_mu - q A_mu(x),   H = -mu^2/2 on shell
//
// Equations of motion in the affine parameter lambda (proper time / mu):
//   dx^mu/dlambda =  dH/dp_mu = g^{mu nu} pi_nu
//   dp_mu/dlambda = -dH/dx^mu              (obtained with dual numbers: no hand-coded derivative)
//
// Nothing here knows about Kerr-Newman: it works with the Spacetime and Field concepts only.
#pragma once

#include <array>
#include <cmath>
#include <limits>

#include "halo/concepts.hpp"
#include "halo/dual.hpp"
#include "halo/state.hpp"

namespace halo {

// A spacetime, a field and a particle (charge-to-mass q = qt * mu, mass mu).
template <class Sp, class Fl>
    requires Spacetime<Sp> && Field<Fl>
struct System {
    Sp spacetime;
    Fl field;
    double q = 0.0;   // charge q = qt * mu
    double mu = 1.0;  // rest mass
};

template <class Sp, class Fl>
System<Sp, Fl> make_system(const Sp& sp, const Fl& fl, double qt, double mu = 1.0) {
    return System<Sp, Fl>{sp, fl, qt * mu, mu};
}

// pi_mu = p_mu - q A_mu, for any scalar type.  PLAN section 1.3.
template <class Scalar, class Sp, class Fl>
Vec4<Scalar> kinetic_momentum(const System<Sp, Fl>& sys, const std::array<Scalar, 4>& x,
                              const std::array<Scalar, 4>& p) {
    const Vec4<Scalar> A = sys.field.template A<Scalar>(x);
    Vec4<Scalar> pi;
    for (int m = 0; m < 4; ++m) pi(m) = p[m] - Scalar(sys.q) * A(m);
    return pi;
}

// H = 1/2 g^{mu nu} pi_mu pi_nu.  PLAN section 1.3.
template <class Scalar, class Sp, class Fl>
Scalar hamiltonian(const System<Sp, Fl>& sys, const std::array<Scalar, 4>& x,
                   const std::array<Scalar, 4>& p) {
    const Mat4<Scalar> gi = sys.spacetime.template g_inv<Scalar>(x);
    const Vec4<Scalar> pi = kinetic_momentum<Scalar>(sys, x, p);
    Scalar h = Scalar(0.0);
    for (int m = 0; m < 4; ++m)
        for (int n = 0; n < 4; ++n) h += Scalar(0.5) * gi(m, n) * pi(m) * pi(n);
    return h;
}

// The Hamiltonian vector field: dy/dlambda for y = (x, p).  PLAN section 1.3.
// dx/dlambda = g^{mu nu} pi_nu (plain doubles); dp_mu/dlambda = -dH/dx^mu from four dual
// passes (one seeded coordinate each). The t and phi passes return exactly 0 for a
// stationary axisymmetric model; they are not skipped so the code stays model-agnostic.
template <class Sp, class Fl>
Vec8 hamilton_flow(const System<Sp, Fl>& sys, const Vec8& y) {
    using D = Dual<double>;
    const State<double> s = unpack(y);

    const Mat4<double> gi = sys.spacetime.template g_inv<double>(s.x);
    const Vec4<double> pi = kinetic_momentum<double>(sys, s.x, s.p);
    const Vec4<double> xdot = gi * pi;

    std::array<D, 4> pd;
    for (int k = 0; k < 4; ++k) pd[k] = D(s.p[k]);

    Vec8 f;
    for (int i = 0; i < 4; ++i) {
        std::array<D, 4> xd;
        for (int k = 0; k < 4; ++k) xd[k] = (k == i) ? variable(s.x[k]) : D(s.x[k]);
        f(i) = xdot(i);
        f(4 + i) = -hamiltonian<D>(sys, xd, pd).d;  // dp_i/dlambda = -dH/dx^i
    }
    return f;
}

// Solve the mass shell H = -mu^2/2 for p_t, given x, p_r, p_theta, p_phi. PLAN sections 1.3-1.4.
// With pi_t unknown: a pi_t^2 + 2 b pi_t + c = 0, a = g^{tt}, b = sum_i g^{t i} pi_i,
// c = sum_{ij} g^{ij} pi_i pi_j + mu^2. The FUTURE-DIRECTED root has u^t = a pi_t + b > 0,
// i.e. pi_t = (-b + sqrt(b^2 - a c)) / a. Returns NaN if b^2 - a c < 0 (forbidden region).
template <class Sp, class Fl>
double mass_shell_p_t(const System<Sp, Fl>& sys, const std::array<double, 4>& x, double p_r,
                      double p_theta, double p_phi) {
    const Mat4<double> gi = sys.spacetime.template g_inv<double>(x);
    const Vec4<double> A = sys.field.template A<double>(x);
    std::array<double, 4> p = {0.0, p_r, p_theta, p_phi};
    Vec4<double> pi;
    for (int m = 1; m < 4; ++m) pi(m) = p[m] - sys.q * A(m);
    pi(0) = 0.0;

    const double a = gi(0, 0);
    double b = 0.0, c = sys.mu * sys.mu;
    for (int i = 1; i < 4; ++i) {
        b += gi(0, i) * pi(i);
        for (int j = 1; j < 4; ++j) c += gi(i, j) * pi(i) * pi(j);
    }
    const double disc = b * b - a * c;
    if (!(disc >= 0.0)) return std::numeric_limits<double>::quiet_NaN();
    const double pi_t = (-b + std::sqrt(disc)) / a;
    return pi_t + sys.q * A(0);
}

}  // namespace halo
