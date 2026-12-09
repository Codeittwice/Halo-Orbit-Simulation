// M2 acceptance tests for dual.hpp (PLAN section 5, M2).
// Expected derivatives are analytic (calculus by hand), or central finite
// differences computed from plain-double evaluation: never from dual output.
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <random>

#include <catch2/catch_test_macros.hpp>

#include "halo/dual.hpp"
#include "halo/fields/kn_charge.hpp"
#include "halo/spacetimes/kerr_newman.hpp"

using halo::Dual;
using halo::Mat4;
using halo::variable;
using halo::variable2;

namespace {

constexpr double kPi = 3.14159265358979323846;
using D = Dual<double>;
using DD = Dual<Dual<double>>;

bool close(double a, double b, double tol) {
    return std::abs(a - b) <= tol * std::max({1.0, std::abs(a), std::abs(b)});
}

}  // namespace

TEST_CASE("elementary functions: exact derivatives", "[dual][m2]") {
    using std::cos; using std::sin; using std::sqrt;
    for (double x : {0.3, 1.0, 2.5, 7.0}) {
        const D X = variable(x);
        REQUIRE(close(halo::sin(X).d, std::cos(x), 1e-15));
        REQUIRE(close(halo::cos(X).d, -std::sin(x), 1e-15));
        REQUIRE(close(halo::sqrt(X).d, 0.5 / std::sqrt(x), 1e-15));
        // values are untouched
        REQUIRE(halo::sin(X).v == std::sin(x));
        REQUIRE(halo::sqrt(X).v == std::sqrt(x));
    }
}

TEST_CASE("sum, product, quotient rules and constants", "[dual][m2]") {
    const double x = 1.7;
    const D X = variable(x);
    REQUIRE(close((X + 3.0).d, 1.0, 1e-15));
    REQUIRE(close((3.0 - X).d, -1.0, 1e-15));
    REQUIRE(close((X * X).d, 2.0 * x, 1e-15));
    REQUIRE(close((X * X * X).d, 3.0 * x * x, 1e-15));
    REQUIRE(close((5.0 * X).d, 5.0, 1e-15));
    REQUIRE(close((1.0 / X).d, -1.0 / (x * x), 1e-15));       // d(1/x) = -1/x^2
    REQUIRE(close((X / (X + 1.0)).d, 1.0 / ((x + 1.0) * (x + 1.0)), 1e-15));  // d(x/(x+1))
    REQUIRE(close((-X).d, -1.0, 1e-15));
    D acc = X; acc += X; acc *= X;  // (x + x) * x = 2x^2 -> 4x
    REQUIRE(close(acc.d, 4.0 * x, 1e-15));
}

TEST_CASE("chain rule on a composite function", "[dual][m2]") {
    // f(x) = sin(x^2) / sqrt(1 + x),  f' = [2x cos(x^2) sqrt(1+x) - sin(x^2)/(2 sqrt(1+x))] / (1+x)
    for (double x : {0.2, 0.9, 1.6, 3.1}) {
        const D X = variable(x);
        const D f = halo::sin(X * X) / halo::sqrt(D(1.0) + X);
        const double s = std::sqrt(1.0 + x);
        const double exact =
            (2.0 * x * std::cos(x * x) * s - std::sin(x * x) / (2.0 * s)) / (1.0 + x);
        REQUIRE(close(f.v, std::sin(x * x) / s, 1e-15));
        REQUIRE(close(f.d, exact, 1e-14));
    }
}

TEST_CASE("chain rule with a NON-unit inner derivative (reviewer gap)", "[dual][m2]") {
    // Every function must multiply by the inner derivative a.d; seeding a.d = 1
    // would hide a dropped factor. Here a = (x, 2.5), i.e. da/dt = 2.5.
    const double x = 0.8, k = 2.5;
    const D a(x, k);
    REQUIRE(close(halo::sin(a).d, k * std::cos(x), 1e-15));
    REQUIRE(close(halo::cos(a).d, -k * std::sin(x), 1e-15));
    REQUIRE(close(halo::sqrt(a).d, k * 0.5 / std::sqrt(x), 1e-15));
    // cos(2x) and sqrt(3x) via composition: d/dx = -2 sin(2x), sqrt(3)/(2 sqrt(x))
    const D X = variable(x);
    REQUIRE(close(halo::cos(2.0 * X).d, -2.0 * std::sin(2.0 * x), 1e-15));
    REQUIRE(close(halo::sqrt(3.0 * X).d, std::sqrt(3.0) / (2.0 * std::sqrt(x)), 1e-15));
    // quotient with non-unit derivatives on both sides: (u/w)' = (u'w - u w')/w^2
    const D u(2.0, 3.0), w(5.0, -4.0);
    REQUIRE(close((u / w).d, (3.0 * 5.0 - 2.0 * (-4.0)) / 25.0, 1e-15));
}

TEST_CASE("remaining operators: -=, /=, <=, >=, abs", "[dual][m2]") {
    D a(6.0, 2.0);
    a -= D(1.0, 0.5);  // (5, 1.5)
    REQUIRE((a.v == 5.0 && a.d == 1.5));
    a /= D(2.0, 1.0);  // (2.5, (1.5 - 2.5*1)/2 = -0.5)
    REQUIRE(close(a.v, 2.5, 1e-15));
    REQUIRE(close(a.d, -0.5, 1e-15));
    REQUIRE(D(1.0) <= D(1.0));
    REQUIRE(D(2.0) >= D(1.0));
    REQUIRE_FALSE(D(1.0) >= D(2.0));
    REQUIRE(halo::abs(D(3.0, 2.0)).d == 2.0);   // positive: derivative unchanged
    REQUIRE(halo::abs(D(-3.0, 2.0)).d == -2.0); // negative: derivative flips
    REQUIRE(halo::abs(D(0.0, 2.0)).d == 2.0);   // convention at 0: the +branch (documented)
}

TEST_CASE("sqrt of a constant zero has derivative 0, not NaN (reviewer finding)",
          "[dual][m2][edge]") {
    // Nothing is seeded, so the derivative must be 0 even though sqrt'(0) is infinite.
    const D z = halo::sqrt(D(0.0));
    REQUIRE(z.v == 0.0);
    REQUIRE(z.d == 0.0);
    // e.g. d/dr sqrt(sin^2 theta) at theta = 0 with only r seeded: a sum must not be poisoned.
    const D total = variable(1.5) + halo::sqrt(D(0.0));
    REQUIRE(total.d == 1.0);
    // A SEEDED zero genuinely has an infinite derivative; the code must not hide that.
    REQUIRE(std::isinf(halo::sqrt(variable(0.0)).d));
    // Same for nested duals: a nested constant zero stays 0 all the way down.
    const DD zz = halo::sqrt(DD(0.0));
    REQUIRE((zz.v.v == 0.0 && zz.v.d == 0.0 && zz.d.v == 0.0 && zz.d.d == 0.0));
}

TEST_CASE("mixed second derivatives need separate inner/outer seeds (reviewer finding)",
          "[dual][m2][hessian]") {
    // f(x, y) = x y^2: f_xy = 2y. x gets the inner epsilon, y the outer one.
    const double x = 1.3, y = 0.7;
    const DD X = halo::seed_inner(x), Y = halo::seed_outer(y);
    const DD f = X * Y * Y;
    REQUIRE(close(f.v.v, x * y * y, 1e-15));
    REQUIRE(close(f.v.d, y * y, 1e-15));        // df/dx
    REQUIRE(close(f.d.v, 2.0 * x * y, 1e-15));  // df/dy
    REQUIRE(close(f.d.d, 2.0 * y, 1e-15));      // d2f/dxdy
    // Pitfall made visible: variable2 on BOTH inputs puts the same epsilons on x and y,
    // so .d.d is H_xx + 2 H_xy + H_yy, not H_xy. (Here: 0 + 2*(2y) + 2x = 4y + 2x.)
    const DD fw = halo::variable2(x) * halo::variable2(y) * halo::variable2(y);
    REQUIRE(close(fw.d.d, 4.0 * y + 2.0 * x, 1e-14));
    REQUIRE(std::abs(fw.d.d - f.d.d) > 1.0);  // clearly different: do not use variable2 for mixed terms
}

TEST_CASE("Hessian entry of the toy Hamiltonian: mixed d2H/dr dtheta", "[dual][m2][hessian]") {
    const halo::KerrNewman kn(halo::SpacetimeParams{1.0, 0.8, 0.7});
    const halo::KNCharge field(halo::SpacetimeParams{1.0, 0.8, 0.7});
    const double q = -3.0;
    const std::array<double, 4> p0 = {-0.9, 0.3, 0.2, 1.4};
    const auto H = [&](const auto& x) {
        using S = std::decay_t<decltype(x[0])>;
        const Mat4<S> gi = kn.g_inv<S>(x);
        const halo::Vec4<S> A = field.A<S>(x);
        halo::Vec4<S> pi;
        for (int m = 0; m < 4; ++m) pi(m) = S(p0[m]) - S(q) * A(m);
        S h = S(0.0);
        for (int m = 0; m < 4; ++m)
            for (int n = 0; n < 4; ++n) h += S(0.5) * gi(m, n) * pi(m) * pi(n);
        return h;
    };
    const double r = 2.2, th = 1.1;
    // r inner, theta outer
    const std::array<DD, 4> a = {DD(0.0), halo::seed_inner(r), halo::seed_outer(th), DD(0.0)};
    // theta inner, r outer (roles swapped): the mixed partial must be the same number
    const std::array<DD, 4> b = {DD(0.0), halo::seed_outer(r), halo::seed_inner(th), DD(0.0)};
    const double hrt_a = H(a).d.d, hrt_b = H(b).d.d;
    REQUIRE(close(hrt_a, hrt_b, 1e-12));
    // Independent: central difference in theta of the dual first derivative dH/dr.
    const auto dHdr = [&](double t) {
        const std::array<D, 4> x = {D(0.0), variable(r), D(t), D(0.0)};
        return H(x).d;
    };
    const double h = 1e-5;
    const double fd = (dHdr(th + h) - dHdr(th - h)) / (2 * h);
    INFO("dual " << hrt_a << " fd " << fd);
    REQUIRE(std::abs(fd) > 1e-3);  // a genuinely nonzero Hessian entry
    REQUIRE(close(hrt_a, fd, 1e-6));
}

TEST_CASE("type-safety: no silent lift from Dual to nested Dual; constants convert",
          "[dual][m2][edge]") {
    static_assert(!std::is_convertible_v<D, DD>, "a D mixed into DD code must be a compile error");
    static_assert(std::is_constructible_v<DD, D>, "explicit construction is still possible");
    static_assert(std::is_convertible_v<double, D>);
    static_assert(std::is_convertible_v<double, DD>);
    static_assert(std::is_convertible_v<int, DD>);
    REQUIRE(DD(2).v.v == 2.0);
    // unary plus
    const D a(1.5, 2.5);
    REQUIRE(((+a).v == 1.5 && (+a).d == 2.5));
}

TEST_CASE("isfinite/isnan/isinf look at the derivative too", "[dual][m2][edge]") {
    const double nan = std::nan(""), inf = HUGE_VAL;
    REQUIRE(halo::isfinite(D(1.0, 2.0)));
    REQUIRE_FALSE(halo::isfinite(D(1.0, nan)));   // NaN hidden in the derivative is visible
    REQUIRE_FALSE(halo::isfinite(D(inf, 0.0)));
    REQUIRE(halo::isnan(D(1.0, nan)));
    REQUIRE_FALSE(halo::isnan(D(1.0, 2.0)));
    REQUIRE(halo::isinf(D(1.0, inf)));
    REQUIRE_FALSE(halo::isfinite(DD(D(1.0, 0.0), D(0.0, nan))));  // nested: recurses
    // Eigen's allFinite() relies on these.
    Mat4<D> m = Mat4<D>::Identity();
    REQUIRE(m.allFinite());
    m(1, 2) = D(0.0, nan);
    REQUIRE_FALSE(m.allFinite());
}

TEST_CASE("Eigen operations on Dual matrices beyond g * g^-1", "[dual][m2][eigen]") {
    Mat4<D> m = Mat4<D>::Identity() * D(2.0, 1.0);  // 2 I with d = 1 on the diagonal
    const Mat4<D> s = m + m;
    REQUIRE((s(0, 0).v == 4.0 && s(0, 0).d == 2.0));
    REQUIRE((m.trace().v == 8.0 && m.trace().d == 4.0));
    const Mat4<D> sc = m * D(3.0, 0.5);  // (2,1)*(3,.5): v = 6, d = 1*3 + 2*.5 = 4
    REQUIRE((sc(2, 2).v == 6.0 && sc(2, 2).d == 4.0));

    // 2x2 inverse and determinant: A(x) = [[x, 1], [1, x]], det = x^2 - 1,
    // A^-1 = 1/(x^2-1) [[x, -1], [-1, x]],  d/dx (A^-1)_00 = -(x^2 + 1)/(x^2 - 1)^2.
    const double x = 2.0;
    Eigen::Matrix<D, 2, 2> A;
    A << variable(x), D(1.0), D(1.0), variable(x);
    const D det = A.determinant();
    REQUIRE(close(det.v, x * x - 1.0, 1e-15));
    REQUIRE(close(det.d, 2.0 * x, 1e-15));
    const Eigen::Matrix<D, 2, 2> Ai = A.inverse();
    REQUIRE(close(Ai(0, 0).v, x / (x * x - 1.0), 1e-14));
    REQUIRE(close(Ai(0, 0).d, -(x * x + 1.0) / ((x * x - 1.0) * (x * x - 1.0)), 1e-14));
}

TEST_CASE("comparisons use the value only", "[dual][m2]") {
    const D a(1.0, 100.0), b(2.0, -100.0);
    REQUIRE(a < b);
    REQUIRE(b > a);
    REQUIRE(a <= a);
    REQUIRE(a != b);
    REQUIRE(a == D(1.0, 0.0));
    REQUIRE(halo::abs(D(-2.0, 1.0)).d == -1.0);
}

TEST_CASE("nested duals give exact second derivatives of a polynomial", "[dual][m2]") {
    // p(x) = x^3 - 2x^2 + 5x + 7,  p' = 3x^2 - 4x + 5,  p'' = 6x - 4
    for (double x : {-1.5, 0.0, 0.7, 2.0, 5.3}) {
        const DD X = variable2(x);
        const DD p = X * X * X - 2.0 * X * X + 5.0 * X + 7.0;
        REQUIRE(close(p.v.v, x * x * x - 2 * x * x + 5 * x + 7, 1e-14));
        REQUIRE(close(p.d.v, 3 * x * x - 4 * x + 5, 1e-14));  // f'
        REQUIRE(close(p.v.d, 3 * x * x - 4 * x + 5, 1e-14));  // f' again (symmetry of the nest)
        REQUIRE(close(p.d.d, 6 * x - 4, 1e-14));              // f''
    }
}

TEST_CASE("nested duals through sin, cos, sqrt, quotient", "[dual][m2]") {
    for (double x : {0.4, 1.3, 2.2}) {
        const DD X = variable2(x);
        // (x sin x)'' = 2 cos x - x sin x
        REQUIRE(close((X * halo::sin(X)).d.d, 2 * std::cos(x) - x * std::sin(x), 1e-14));
        // (sqrt x)'' = -1/4 x^{-3/2}
        REQUIRE(close(halo::sqrt(X).d.d, -0.25 * std::pow(x, -1.5), 1e-14));
        // (cos x)'' = -cos x
        REQUIRE(close(halo::cos(X).d.d, -std::cos(x), 1e-14));
        // (1/x)'' = 2/x^3
        REQUIRE(close((DD(1.0) / X).d.d, 2.0 / (x * x * x), 1e-14));
    }
}

TEST_CASE("Sigma second derivatives (nested) match calculus", "[dual][m2][kerr_newman]") {
    // Sigma = r^2 + a^2 cos^2 theta: d2/dr2 = 2, d2/dtheta2 = -2 a^2 cos(2 theta), mixed = 0
    const double a = 0.8;
    const halo::KerrNewman kn(halo::SpacetimeParams{1.0, a, 0.7});
    const double r = 1.9, th = 0.9;
    REQUIRE(close(kn.Sigma<DD>(variable2(r), DD(th)).d.d, 2.0, 1e-14));
    REQUIRE(close(kn.Sigma<DD>(DD(r), variable2(th)).d.d, -2.0 * a * a * std::cos(2 * th), 1e-14));
}

TEST_CASE("KerrNewman on duals: values equal the double version, products stay identity",
          "[dual][m2][kerr_newman]") {
    const halo::KerrNewman kn(halo::SpacetimeParams{1.0, 0.8, 0.7});
    const double r = 1.9, th = 0.9;
    const std::array<D, 4> xd = {D(0.0), variable(r), D(th), D(0.0)};
    const Mat4<D> g = kn.g<D>(xd);
    const Mat4<D> gi = kn.g_inv<D>(xd);
    const Mat4<double> gv = kn.g<double>({0.0, r, th, 0.0});
    const Mat4<D> prod = g * gi;
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            REQUIRE(g(i, j).v == gv(i, j));                       // identical arithmetic
            REQUIRE(std::abs(prod(i, j).v - (i == j ? 1.0 : 0.0)) < 1e-12);
            // d(g g^-1)/dr = 0 (identity is constant): product rule holds through the matrices
            REQUIRE(std::abs(prod(i, j).d) < 1e-11);
        }
    }
}

namespace {

// Step used by the central finite difference below.
double fd_step(const std::array<double, 4>& x, int i) { return 1e-5 * std::max(1.0, std::abs(x[i])); }

// Central finite difference of f(x) with respect to x[i].
template <class F>
Mat4<double> fd_matrix(F f, std::array<double, 4> x, int i) {
    const double h = fd_step(x, i);
    auto xp = x, xm = x;
    xp[i] += h;
    xm[i] -= h;
    return (f(xp) - f(xm)) / (2.0 * h);
}

// d/dx[i] of a matrix function via dual numbers (seed only coordinate i).
template <class FD>
Mat4<double> dual_matrix(FD f, std::array<double, 4> x, int i) {
    std::array<D, 4> xd;
    for (int k = 0; k < 4; ++k) xd[k] = (k == i) ? variable(x[k]) : D(x[k]);
    const Mat4<D> m = f(xd);
    Mat4<double> out;
    for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b) out(a, b) = m(a, b).d;
    return out;
}

// Compare a dual derivative `a` with a central finite difference `b` of the function
// whose values are `f`, step `h`. The allowed gap per entry follows the FD error model:
//     tol = 1e-7 * |derivative|  +  10 * eps * |f| / h
// the second term is the FD's own rounding noise (a small derivative of a large
// function cannot be resolved better; reviewer finding + diagnosed, see validation log).
// Returns the worst |a - b| / tol: the test requires < 1. `rel` receives the worst
// plain relative difference (floor 1e-3) for the log.
double worst_ratio(const Mat4<double>& a, const Mat4<double>& b, const Mat4<double>& f, double h,
                   double& rel) {
    constexpr double eps = 2.220446049250313e-16;
    double worst = 0.0;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
            const double mag = std::max(std::abs(a(i, j)), std::abs(b(i, j)));
            const double tol = 1e-7 * mag + 10.0 * eps * std::abs(f(i, j)) / h;
            const double gap = std::abs(a(i, j) - b(i, j));
            worst = std::max(worst, tol > 0.0 ? gap / tol : (gap > 0.0 ? 1e300 : 0.0));
            rel = std::max(rel, gap / std::max(1e-3, mag));
        }
    return worst;
}

}  // namespace

TEST_CASE("dual derivatives of g and g^-1 match central finite differences (1e-7)",
          "[dual][m2][kerr_newman]") {
    std::mt19937_64 rng(42);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    double ratio_g = 0.0, ratio_gi = 0.0, rel_g = 0.0, rel_gi = 0.0;
    for (const auto& cfg : halo::KerrNewman::example_configs()) {
        const auto kn = halo::KerrNewman::from_json(cfg);
        for (int n = 0; n < 40; ++n) {
            const std::array<double, 4> x = {0.0, 2.5 + 20.0 * u01(rng),
                                             0.3 + (kPi - 0.6) * u01(rng), 0.0};
            for (int i : {1, 2}) {  // d/dr and d/dtheta
                const auto g_d = [&](auto xx) { return kn.g<D>(xx); };
                const auto g_x = [&](auto xx) { return kn.g<double>(xx); };
                const auto gi_d = [&](auto xx) { return kn.g_inv<D>(xx); };
                const auto gi_x = [&](auto xx) { return kn.g_inv<double>(xx); };
                const double h = fd_step(x, i);
                ratio_g = std::max(ratio_g, worst_ratio(dual_matrix(g_d, x, i), fd_matrix(g_x, x, i),
                                                        g_x(x), h, rel_g));
                ratio_gi = std::max(ratio_gi, worst_ratio(dual_matrix(gi_d, x, i),
                                                          fd_matrix(gi_x, x, i), gi_x(x), h, rel_gi));
            }
        }
    }
    std::cout << "[M2] dual vs central FD, worst |gap|/tolerance: d g " << ratio_g << ", d g^-1 "
              << ratio_gi << "   (plain relative gap, floor 1e-3: " << rel_g << ", " << rel_gi
              << ")\n";
    REQUIRE(ratio_g < 1.0);
    REQUIRE(ratio_gi < 1.0);
}

TEST_CASE("Sigma first derivatives are exact (covers where FD is blind)",
          "[dual][m2][kerr_newman]") {
    // dSigma/dr = 2r, dSigma/dtheta = -a^2 sin(2 theta). A small derivative of a large
    // function: the finite-difference test above cannot resolve it, calculus can.
    std::mt19937_64 rng(5);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    for (double a : {0.0, 0.5, 0.8, 1.5}) {
        const halo::KerrNewman kn(halo::SpacetimeParams{1.0, a, 0.4});
        for (int n = 0; n < 50; ++n) {
            const double r = 0.3 + 25.0 * u01(rng), th = 0.1 + (kPi - 0.2) * u01(rng);
            REQUIRE(close(kn.Sigma<D>(variable(r), D(th)).d, 2.0 * r, 1e-14));
            REQUIRE(close(kn.Sigma<D>(D(r), variable(th)).d, -a * a * std::sin(2.0 * th), 1e-14));
        }
    }
}

TEST_CASE("toy Hamiltonian H = 1/2 g^{mu nu} pi_mu pi_nu: dual derivatives vs finite differences",
          "[dual][m2][kerr_newman]") {
    // H(x, p) of PLAN section 1.3 written here as a toy (hamiltonian.hpp arrives in M3).
    const halo::KerrNewman kn(halo::SpacetimeParams{1.0, 0.8, 0.7});
    const halo::KNCharge field(halo::SpacetimeParams{1.0, 0.8, 0.7});
    const double q = -3.0;

    const auto H = [&](const auto& x, const auto& p) {
        using S = std::decay_t<decltype(x[0])>;
        const Mat4<S> gi = kn.g_inv<S>(x);
        const halo::Vec4<S> A = field.A<S>(x);
        halo::Vec4<S> pi;
        for (int m = 0; m < 4; ++m) pi(m) = p[m] - S(q) * A(m);
        S h = S(0.0);
        for (int m = 0; m < 4; ++m)
            for (int n = 0; n < 4; ++n) h += S(0.5) * gi(m, n) * pi(m) * pi(n);
        return h;
    };

    const std::array<double, 4> x0 = {0.0, 2.2, 1.1, 0.0};
    const std::array<double, 4> p0 = {-0.9, 0.3, 0.2, 1.4};

    // Derivative of H with respect to coordinate i (momenta fixed), by dual and by FD.
    for (int i = 0; i < 4; ++i) {
        std::array<D, 4> xd, pd;
        for (int k = 0; k < 4; ++k) {
            xd[k] = (k == i) ? variable(x0[k]) : D(x0[k]);
            pd[k] = D(p0[k]);
        }
        const double dual_deriv = H(xd, pd).d;
        const double h = 1e-5;
        auto xp = x0, xm = x0;
        xp[i] += h;
        xm[i] -= h;
        const double fd = (H(xp, p0) - H(xm, p0)) / (2 * h);
        INFO("coordinate " << i << " dual " << dual_deriv << " fd " << fd);
        if (i == 0 || i == 3) {
            REQUIRE(dual_deriv == 0.0);  // dH/dt = dH/dphi = 0 exactly (stationary, axisymmetric)
        } else {
            REQUIRE(close(dual_deriv, fd, 1e-7));
            // Guard: a dual that silently dropped its derivative would also give 0 above.
            REQUIRE(std::abs(fd) > 1e-3);
            REQUIRE(std::abs(dual_deriv) > 1e-3);
        }
    }

    // Derivative with respect to momentum p_mu is g^{mu nu} pi_nu: check against that.
    const auto gi = kn.g_inv<double>(x0);
    const auto A = field.A<double>(x0);
    for (int m = 0; m < 4; ++m) {
        std::array<D, 4> xd, pd;
        for (int k = 0; k < 4; ++k) {
            xd[k] = D(x0[k]);
            pd[k] = (k == m) ? variable(p0[k]) : D(p0[k]);
        }
        double exact = 0.0;
        for (int n = 0; n < 4; ++n) exact += gi(m, n) * (p0[n] - q * A(n));
        REQUIRE(close(H(xd, pd).d, exact, 1e-13));
    }
}

TEST_CASE("nested duals: second derivative of g^rr agrees with FD of the first derivative",
          "[dual][m2][kerr_newman]") {
    const halo::KerrNewman kn(halo::SpacetimeParams{1.0, 0.8, 0.7});
    const double r = 2.3, th = 1.2;
    // d2 g^{rr} / dr2 by nested duals.
    const std::array<DD, 4> xdd = {DD(0.0), variable2(r), DD(th), DD(0.0)};
    const double second = kn.g_inv<DD>(xdd)(1, 1).d.d;
    // Independent: central difference of the FIRST derivative (itself a dual result).
    const auto first = [&](double rr) {
        const std::array<D, 4> xd = {D(0.0), variable(rr), D(th), D(0.0)};
        return kn.g_inv<D>(xd)(1, 1).d;
    };
    const double h = 1e-4;
    const double fd = (first(r + h) - first(r - h)) / (2 * h);
    REQUIRE(close(second, fd, 1e-6));
    // Analytic for g^rr = Delta/Sigma with Delta'' = 2: spot value via direct calculus.
    const double a2 = 0.8 * 0.8;
    const double Sigma = r * r + a2 * std::cos(th) * std::cos(th);
    const double Delta = r * r - 2 * r + a2 + 0.49;
    const double dD = 2 * r - 2, dS = 2 * r;
    const double analytic =
        (2.0 * Sigma - 2.0 * dD * dS - Delta * 2.0) / (Sigma * Sigma) + 2.0 * Delta * dS * dS / (Sigma * Sigma * Sigma);
    REQUIRE(close(second, analytic, 1e-12));
}
