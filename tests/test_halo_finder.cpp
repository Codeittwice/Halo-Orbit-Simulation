// M5 tests for halo_finder.hpp and stability.hpp. Expected values: Kerr circular-orbit and
// epicyclic closed forms (Kato; Okazaki et al.), the Carter conditions R = R' = Theta = Theta' = 0
// (an independent route to the same orbit), and a halo CONSTRUCTED by solving for (q, L).
#include <algorithm>
#include <cmath>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "halo/halo_finder.hpp"
#include "halo/registry.hpp"

using namespace halo;

namespace {

System<KerrNewman, KNCharge> make_sys(double a, double Q, double qt) {
    KerrNewman sp(SpacetimeParams{1.0, a, Q});
    KNCharge fl = KNCharge::from_json({{"type", "kn_charge"}, {"a", a}, {"Q", Q}});
    return make_system(sp, fl, qt, 1.0);
}

// Kerr prograde circular orbit L (Bardeen et al. 1972): L = sqrt(r) (1 - 2a r^-3/2 + a^2/r^2) / sqrt(1 - 3/r + 2a r^-3/2)
double kerr_L(double a, double r) {
    const double w = std::pow(r, -1.5);
    return std::sqrt(r) * (1 - 2 * a * w + a * a / (r * r)) / std::sqrt(1 - 3 / r + 2 * a * w);
}
double kerr_E(double a, double r) {
    const double w = std::pow(r, -1.5);
    return (1 - 2 / r + a * w) / std::sqrt(1 - 3 / r + 2 * a * w);
}

SearchConfig box(double r_min, double r_max) {
    SearchConfig c;
    c.r_min = r_min;
    c.r_max = r_max;
    c.theta_min = 0.3;
    return c;
}

}  // namespace

TEST_CASE("finder: stable Kerr circular orbit is found as an equatorial minimum", "[m5][finder]") {
    const double a = 0.5, r0 = 10.0;
    const auto sys = make_sys(a, 0.0, 0.0);
    const double L = kerr_L(a, r0);
    const auto pts = find_stationary_points(sys, L, box(5.0, 40.0));
    REQUIRE(!pts.empty());
    const auto it = std::find_if(pts.begin(), pts.end(), [&](const auto& p) { return std::abs(p.r - r0) < 1e-6; });
    REQUIRE(it != pts.end());
    REQUIRE(it->type == PointType::Minimum);
    REQUIRE(it->equatorial);
    REQUIRE(it->E == Catch::Approx(kerr_E(a, r0)).epsilon(1e-10));
    REQUIRE(it->r == Catch::Approx(r0).epsilon(1e-9));
    for (const auto& p : pts) REQUIRE(p.equatorial);  // neutral particles: no halo orbits
}

TEST_CASE("epicyclic frequencies match the Kerr closed forms (independent check of the flow Jacobian)",
          "[m5][stability]") {
    // Kato / Okazaki et al.: with Omega = 1/(r^1.5 + a) (coordinate time),
    //   w_r^2 = Omega^2 (1 - 6/r + 8 a r^-1.5 - 3 a^2/r^2),  w_theta^2 = Omega^2 (1 - 4 a r^-1.5 + 3 a^2/r^2)
    for (double a : {0.0, 0.5, 0.9})
        for (double r : {8.0, 12.0}) {
            const auto sys = make_sys(a, 0.0, 0.0);
            const double L = kerr_L(a, r);
            const auto pts = find_stationary_points(sys, L, box(4.0, 40.0));
            const auto it = std::find_if(pts.begin(), pts.end(), [&](const auto& p) { return std::abs(p.r - r) < 1e-6; });
            REQUIRE(it != pts.end());
            const HaloReport rep = analyze(sys, L, *it);
            const double Om = 1.0 / (std::pow(r, 1.5) + a);
            const double wr = Om * std::sqrt(1 - 6 / r + 8 * a * std::pow(r, -1.5) - 3 * a * a / (r * r));
            const double wt = Om * std::sqrt(1 - 4 * a * std::pow(r, -1.5) + 3 * a * a / (r * r));
            INFO("a=" << a << " r=" << r);
            REQUIRE(rep.epicyclic.purely_imaginary);
            REQUIRE(rep.epicyclic.omega_r / rep.p_t_upper == Catch::Approx(wr).epsilon(1e-8));
            REQUIRE(rep.epicyclic.omega_theta / rep.p_t_upper == Catch::Approx(wt).epsilon(1e-8));
            REQUIRE(rep.residual_max < 1e-10);  // R, R', Theta, Theta' all vanish at a true circular orbit
        }
}

TEST_CASE("finder: stable AND unstable equatorial orbits at the same L; unstable one is a saddle", "[m5][finder]") {
    // Schwarzschild, L = 4: circular orbits at r^2/(r-3) = 16, i.e. r = 4 (unstable) and r = 12 (stable).
    const auto sys = make_sys(0.0, 0.0, 0.0);
    const auto pts = find_stationary_points(sys, 4.0, box(3.5, 40.0));
    const auto find = [&](double r) {
        return std::find_if(pts.begin(), pts.end(), [&](const auto& p) { return std::abs(p.r - r) < 1e-6; });
    };
    REQUIRE(find(4.0) != pts.end());
    REQUIRE(find(12.0) != pts.end());
    REQUIRE(find(4.0)->type == PointType::Saddle);   // radial maximum, polar minimum
    REQUIRE(find(12.0)->type == PointType::Minimum);
    const HaloReport unstable = analyze(sys, 4.0, *find(4.0));
    REQUIRE_FALSE(unstable.epicyclic.purely_imaginary);  // real eigenvalues: radial instability
}

TEST_CASE("finder: nothing to find when no circular orbit exists (neutral, L = 0)", "[m5][finder]") {
    const auto sys = make_sys(0.5, 0.0, 0.0);
    REQUIRE(find_stationary_points(sys, 0.0, box(3.0, 40.0)).empty());
}

TEST_CASE("a CONSTRUCTED off-equator orbit is found and passes the Carter residual checks", "[m5][halo]") {
    // Pick a target (r0, theta0) and solve grad E_eff = 0 for the two unknowns (q~, L) with a small
    // Newton iteration (central finite differences are fine here: they only build the test input).
    const double a = 0.3, Q = 0.9, r0 = 1.5, th0 = 0.7;
    // Start from a coarse-grid exploration of (q~, L) at this target (an off-equator balance exists
    // near q~ = 1.86, L = 0.11: repulsive charge, E > 1, and it is a SADDLE, i.e. an unstable
    // off-equator circular orbit; at a^2=0.6, Q^2=0.95 no isolated balance exists, see validation log).
    double qt = 1.86, L = 0.11;
    const auto grad = [&](double q, double l, double& gr, double& gt) {
        const EffGradient g = gradient_E_eff(make_sys(a, Q, q), l, r0, th0);
        gr = g.r;
        gt = g.theta;
    };
    bool converged = false;
    for (int it = 0; it < 300 && !converged; ++it) {
        double gr, gt;
        grad(qt, L, gr, gt);
        // (the finite-difference Jacobian limits how small this can get; the FINDER below re-converges to 1e-12)
        if (std::hypot(gr, gt) < 1e-11) { converged = true; break; }
        const double h = 1e-6;
        double a1, a2, b1, b2;
        grad(qt + h, L, a1, b1);
        grad(qt - h, L, a2, b2);
        double c1, c2, d1, d2;
        grad(qt, L + h, c1, d1);
        grad(qt, L - h, c2, d2);
        const double j11 = (a1 - a2) / (2 * h), j21 = (b1 - b2) / (2 * h);
        const double j12 = (c1 - c2) / (2 * h), j22 = (d1 - d2) / (2 * h);
        const double det = j11 * j22 - j12 * j21;
        REQUIRE(std::abs(det) > 1e-12);
        qt -= (j22 * gr - j12 * gt) / det * 0.5;
        L -= (-j21 * gr + j11 * gt) / det * 0.5;
    }
    REQUIRE(converged);
    INFO("constructed q~=" << qt << " L=" << L);
    const auto sys = make_sys(a, Q, qt);
    SearchConfig cfg;
    cfg.r_min = 0.6;
    cfg.r_max = 6.0;
    cfg.theta_min = 0.3;
    const auto pts = find_stationary_points(sys, L, cfg);
    const auto it = std::find_if(pts.begin(), pts.end(), [&](const auto& p) {
        return std::abs(p.r - r0) < 1e-6 && std::abs(p.theta - th0) < 1e-6;
    });
    REQUIRE(it != pts.end());
    REQUIRE_FALSE(it->equatorial);
    REQUIRE(it->type == PointType::Saddle);
    REQUIRE(it->grad_norm < 1e-12);
    const HaloReport rep = analyze(sys, L, *it);
    REQUIRE(rep.residual_max < 1e-9);  // R = R' = Theta = Theta' = 0 at an off-equator circular orbit
    REQUIRE(rep.p_t_upper > 0.0);
}

TEST_CASE("hessian_eigenvalues and classify use the off-diagonal term", "[m5][finder]") {
    double e1, e2;
    hessian_eigenvalues({2.0, 1.0, 2.0}, e1, e2);  // [[2,1],[1,2]]: eigenvalues 1 and 3
    REQUIRE(e1 == Catch::Approx(1.0));
    REQUIRE(e2 == Catch::Approx(3.0));
    REQUIRE(classify(e1, e2, 1e-10) == PointType::Minimum);
    hessian_eigenvalues({1.0, 2.0, 1.0}, e1, e2);  // [[1,2],[2,1]]: eigenvalues -1 and 3: a SADDLE although both diagonals > 0
    REQUIRE(e1 == Catch::Approx(-1.0));
    REQUIRE(e2 == Catch::Approx(3.0));
    REQUIRE(classify(e1, e2, 1e-10) == PointType::Saddle);
    hessian_eigenvalues({-2.0, 0.5, -3.0}, e1, e2);
    REQUIRE(classify(e1, e2, 1e-10) == PointType::Maximum);
    hessian_eigenvalues({1.0, 1.0, 1.0}, e1, e2);  // eigenvalues 0 and 2: degenerate
    REQUIRE(classify(e1, e2, 1e-10) == PointType::Degenerate);
}

TEST_CASE("E2_lt_1 reports whether E^2 < 1", "[m5][finder]") {
    const auto bound = make_sys(0.5, 0.0, 0.0);
    const double L = kerr_L(0.5, 10.0);
    const auto pts = find_stationary_points(bound, L, box(5.0, 40.0));
    const auto it = std::find_if(pts.begin(), pts.end(), [](const auto& p) { return std::abs(p.r - 10.0) < 1e-6; });
    REQUIRE(it != pts.end());
    REQUIRE(analyze(bound, L, *it).E2_lt_1);  // E = 0.97 < 1: bound
    // a repulsive-charge saddle with E > 1 (constructed orbit of the test above)
    const auto hot = make_sys(0.3, 0.9, 1.862143);
    SearchConfig cfg;
    cfg.r_min = 0.6; cfg.r_max = 6.0; cfg.theta_min = 0.3;
    const auto hp = find_stationary_points(hot, 0.111076, cfg);
    REQUIRE(!hp.empty());
    REQUIRE(hp.front().E > 1.0);
    REQUIRE_FALSE(analyze(hot, 0.111076, hp.front()).E2_lt_1);
}

TEST_CASE("unstable orbit: ONE oscillating pair is assigned to exactly one slot (no duplicate, no swap)",
          "[m5][stability]") {
    // Schwarzschild r = 4, L = 4: radially unstable (real pair), vertically stable (oscillating pair).
    // Vertical frequency in coordinate time: Omega = r^-1.5 (a = 0: w_theta = Omega).
    const auto sys = make_sys(0.0, 0.0, 0.0);
    const auto pts = find_stationary_points(sys, 4.0, box(3.5, 40.0));
    const auto it = std::find_if(pts.begin(), pts.end(), [](const auto& p) { return std::abs(p.r - 4.0) < 1e-6; });
    REQUIRE(it != pts.end());
    const HaloReport rep = analyze(sys, 4.0, *it);
    REQUIRE(std::isnan(rep.epicyclic.omega_r));  // the radial pair is real (growth), not oscillating
    REQUIRE(rep.epicyclic.omega_theta / rep.p_t_upper == Catch::Approx(std::pow(4.0, -1.5)).epsilon(1e-8));
}

TEST_CASE("off-equator halo minimum: frequencies equal eig(g^{ij} * p^t * Hess E_eff) (independent route)",
          "[m5][stability]") {
    // At a stationary point of E_eff, H_qq = p^t Hess(E_eff) (differentiate the mass shell twice) and
    // H_pp = diag(g^rr, g^thth), so omega^2 = eig(H_pp H_qq): built from E_eff alone, no flow Jacobian.
    const auto sys = make_sys(std::sqrt(0.6), std::sqrt(0.95), -5.0);
    SearchConfig cfg;
    cfg.r_min = 0.3; cfg.r_max = 6.0; cfg.theta_min = 0.2;
    const auto pts = find_stationary_points(sys, 0.5, cfg);
    const auto it = std::find_if(pts.begin(), pts.end(), [](const auto& p) { return !p.equatorial && p.type == PointType::Minimum; });
    REQUIRE(it != pts.end());  // a halo minimum exists at L = 0.5 (see validation log: pitchfork at L_crit ~ 0.94)
    const HaloReport rep = analyze(sys, 0.5, *it);
    REQUIRE(rep.epicyclic.purely_imaginary);
    const auto gi = sys.spacetime.g_inv<double>({0.0, it->r, it->theta, 0.0});
    const EffHessian H = hessian_E_eff(sys, 0.5, it->r, it->theta);
    const double pt = rep.p_t_upper;
    Eigen::Matrix2d M;
    M << gi(1, 1) * pt * H.rr, gi(1, 1) * pt * H.rtheta, gi(2, 2) * pt * H.rtheta, gi(2, 2) * pt * H.thetatheta;
    Eigen::EigenSolver<Eigen::Matrix2d> es(M);
    double a = es.eigenvalues()(0).real(), b = es.eigenvalues()(1).real();
    if (a > b) std::swap(a, b);
    double w1 = rep.epicyclic.omega_r, w2 = rep.epicyclic.omega_theta;
    REQUIRE(std::isfinite(w1));
    REQUIRE(std::isfinite(w2));
    REQUIRE(w1 != w2);
    double lo = std::min(w1 * w1, w2 * w2), hi = std::max(w1 * w1, w2 * w2);
    REQUIRE(lo == Catch::Approx(a).epsilon(1e-8));
    REQUIRE(hi == Catch::Approx(b).epsilon(1e-8));
    REQUIRE(rep.E_lt_mu);       // E = -1.87 < mu: bound, although E^2 = 3.5 > 1
    REQUIRE_FALSE(rep.E2_lt_1);
    REQUIRE(rep.residual_max < 1e-10);
}

TEST_CASE("flat valley (M8 index 480, r ~ 4.4e3): one orbit, not 25 roots, and it is equatorial", "[m5][finder][regression]") {
    // Found by the M8 scan: smallest Hessian eigenvalue ~ 1e-10, Newton runs ended at slightly different points
    // of the same valley and were all reported (some as off-equator "halos" with theta = pi/2 to 8 digits).
    const auto sys = make_sys(3.7562320813434709, 259.00089597526596, -0.054671085734172342);
    SearchConfig cfg;
    cfg.r_min = 0.8046752388002038; cfg.r_max = 5180.017919505319;
    const double L = -16.952375250695017;
    const auto pts = find_stationary_points(sys, L, cfg);
    int near = 0;
    for (const auto& p : pts)
        if (std::abs(p.r - 4437.87) < 0.01 * 4437.87) {
            ++near;
            CHECK(p.equatorial);
        }
    CHECK(near >= 1);
    CHECK(near <= 2);
}
