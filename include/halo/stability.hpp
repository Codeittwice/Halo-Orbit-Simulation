// stability.hpp: second stability check and epicyclic frequencies at a stationary
// point of E_eff (PLAN section 1.4, last bullet; section 4 step 5).
//
// At a circular orbit (r0, theta0) with p_r = p_theta = 0 the reduced phase space is
// s = (r, theta, p_r, p_theta); t and phi are cyclic, so p_t = -E and p_phi = L are constants.
//   ds/dlambda = ( dH/dp_r, dH/dp_theta, -dH/dr, -dH/dtheta )
// Its Jacobian J = [ Hm(p, s) ; -Hm(q, s) ] (rows of the 4x4 Hessian Hm of H in s) is built
// with nested dual numbers. For a stable orbit all eigenvalues are purely imaginary,
// +-i w_r and +-i w_theta (w in the affine parameter lambda; divide by p^t for coordinate time).
#pragma once

#include <Eigen/Dense>
#include <array>
#include <cmath>
#include <algorithm>
#include <complex>
#include <limits>
#include <vector>

#include "halo/dual.hpp"
#include "halo/hamiltonian.hpp"

namespace halo {

struct Epicyclic {
    double max_abs_re = std::numeric_limits<double>::quiet_NaN();  // max |Re(eigenvalue)|: ~0 if stable
    double omega_r = std::numeric_limits<double>::quiet_NaN();      // |Im| of the radial-like pair (lambda)
    double omega_theta = std::numeric_limits<double>::quiet_NaN();  // |Im| of the polar-like pair (lambda)
    bool purely_imaginary = false;                                  // max_abs_re below the tolerance
};

// 4x4 Hessian of H in s = (r, theta, p_r, p_theta) at the circular-orbit point.
template <class Sp, class Fl>
Eigen::Matrix4d hessian_H_reduced(const System<Sp, Fl>& sys, double r, double theta, double E, double L,
                                  double p_r = 0.0, double p_theta = 0.0) {
    using D2 = Dual<Dual<double>>;
    const double s0[4] = {r, theta, p_r, p_theta};
    const auto eval = [&](int i, int j) {
        // seed variable i with the inner epsilon and j with the outer one (variable2 if equal)
        D2 v[4];
        for (int k = 0; k < 4; ++k) v[k] = D2(s0[k]);
        if (i == j) {
            v[i] = variable2(s0[i]);
        } else {
            v[i] = seed_inner(s0[i]);
            v[j] = seed_outer(s0[j]);
        }
        const std::array<D2, 4> x = {D2(0.0), v[0], v[1], D2(0.0)};
        const std::array<D2, 4> p = {D2(-E), v[2], v[3], D2(L)};
        return hamiltonian<D2>(sys, x, p).d.d;
    };
    Eigen::Matrix4d Hm;
    for (int i = 0; i < 4; ++i)
        for (int j = i; j < 4; ++j) Hm(i, j) = Hm(j, i) = eval(i, j);
    return Hm;
}

// Flow Jacobian J at the point; eigenvalues give the epicyclic frequencies.
template <class Sp, class Fl>
Epicyclic epicyclic_frequencies(const System<Sp, Fl>& sys, double r, double theta, double E, double L,
                                double re_tol = 1e-8) {
    const Eigen::Matrix4d Hm = hessian_H_reduced(sys, r, theta, E, L);
    Eigen::Matrix4d J;
    J.topRows<2>() = Hm.bottomRows<2>();   // d(dH/dp)/ds
    J.bottomRows<2>() = -Hm.topRows<2>();  // -d(dH/dq)/ds
    Eigen::EigenSolver<Eigen::Matrix4d> es(J);
    Epicyclic e;
    if (es.info() != Eigen::Success) return e;
    e.max_abs_re = 0.0;
    // Collect the oscillating pairs (Im > 0, one per +- pair) with a score "radial minus polar
    // character" of their eigenvector. Each slot gets a DISTINCT pair; a slot without a pair stays NaN
    // (e.g. an unstable orbit has one real pair and so only one oscillating pair).
    struct Pair { double w, score; };
    std::vector<Pair> pairs;
    for (int k = 0; k < 4; ++k) {
        const std::complex<double> ev = es.eigenvalues()(k);
        e.max_abs_re = std::max(e.max_abs_re, std::abs(ev.real()));
        if (ev.imag() <= 0.0 || std::abs(ev.real()) > re_tol * std::max(1.0, std::abs(ev.imag()))) continue;
        const Eigen::Vector4cd v = es.eigenvectors().col(k);
        pairs.push_back({ev.imag(), std::norm(v(0)) + std::norm(v(2)) - std::norm(v(1)) - std::norm(v(3))});
    }
    // Character is only a LABEL for mixed modes (r and theta mix off the equator): the set {w_r, w_theta}
    // is exact, which slot a mixed mode gets is by dominant weight.
    std::sort(pairs.begin(), pairs.end(), [](const Pair& a, const Pair& b) { return a.score > b.score; });
    double w_r = std::numeric_limits<double>::quiet_NaN(), w_t = w_r;
    if (pairs.size() >= 2) { w_r = pairs.front().w; w_t = pairs.back().w; }
    else if (pairs.size() == 1) (pairs[0].score >= 0.0 ? w_r : w_t) = pairs[0].w;
    e.omega_r = w_r;
    e.omega_theta = w_t;
    e.purely_imaginary = e.max_abs_re < re_tol;
    return e;
}

}  // namespace halo
