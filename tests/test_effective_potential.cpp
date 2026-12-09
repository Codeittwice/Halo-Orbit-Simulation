// M4 acceptance tests for effective_potential.hpp (PLAN section 5, M4).
// Expected values are textbook closed forms written independently of the code.
#include <algorithm>
#include <cmath>
#include <optional>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "halo/effective_potential.hpp"
#include "halo/invariants.hpp"
#include "halo/orbit.hpp"
#include "halo/registry.hpp"

using namespace halo;

namespace {

constexpr double kHalfPi = 1.5707963267948966;

System<KerrNewman, KNCharge> make_sys(double a, double Q, double qt) {
    KerrNewman sp(SpacetimeParams{1.0, a, Q});
    KNCharge fl = KNCharge::from_json({{"type", "kn_charge"}, {"a", a}, {"Q", Q}});
    return make_system(sp, fl, qt, 1.0);
}

// Bardeen-Press-Teukolsky (1972): prograde (-) / retrograde (+) ISCO of Kerr, M = 1.
double bpt_isco(double a, int direction) {
    const double Z1 = 1 + std::cbrt(1 - a * a) * (std::cbrt(1 + a) + std::cbrt(1 - a));
    const double Z2 = std::sqrt(3 * a * a + Z1 * Z1);
    const double root = std::sqrt((3 - Z1) * (3 + Z1 + 2 * Z2));
    return direction > 0 ? 3 + Z2 - root : 3 + Z2 + root;
}

// Kerr circular-orbit E and L (Bardeen et al. 1972, eq. 2.12), s = +1 prograde, -1 retrograde.
void kerr_circular(double a, double r, int s, double& E, double& L) {
    const double w = std::pow(r, -1.5);
    const double den = std::sqrt(1 - 3 / r + 2 * s * a * w);
    E = (1 - 2 / r + s * a * w) / den;
    L = s * std::sqrt(r) * (1 - 2 * s * a * w + a * a / (r * r)) / den;
}

}  // namespace

TEST_CASE("E_eff equals the Schwarzschild closed form on the equator", "[m4][potential]") {
    const auto sys = make_sys(0.0, 0.0, 0.0);
    for (double r : {3.5, 6.0, 12.0})
        for (double L : {0.0, 3.0, -4.0}) {
            // Schwarzschild: E^2 = (1-2/r)(1 + L^2/r^2)  =>  E = sqrt(...)
            const double E = std::sqrt((1 - 2 / r) * (1 + L * L / (r * r)));
            REQUIRE(E_eff<double>(sys, L, r, kHalfPi) == Catch::Approx(E).epsilon(1e-13));
        }
}

TEST_CASE("E_eff equals the Reissner-Nordstrom closed form (charge term sign)", "[m4][potential]") {
    // a = 0: E = q Q / r + sqrt(f (1 + L^2 / r^2)), f = 1 - 2/r + Q^2/r^2   (mu = 1)
    for (double qt : {-0.7, 0.4}) {
        const double Q = 0.6;
        const auto sys = make_sys(0.0, Q, qt);
        for (double r : {3.0, 8.0})
            for (double theta : {0.8, kHalfPi}) {
                const double L = 2.5 * std::sin(theta);  // keep the angular term simple
                const double f = 1 - 2 / r + Q * Q / (r * r);
                const double E = qt * Q / r + std::sqrt(f * (1 + L * L / (r * r * std::sin(theta) * std::sin(theta))));
                REQUIRE(E_eff<double>(sys, L, r, theta) == Catch::Approx(E).epsilon(1e-12));
            }
    }
}

TEST_CASE("E_eff: future-directed (p^t > 0), theta -> pi - theta symmetric", "[m4][potential]") {
    const auto sys = make_sys(0.7, 0.5, -0.4);
    for (double r : {2.0, 5.0})
        for (double th : {0.6, 1.2}) {
            const double E = E_eff<double>(sys, 2.0, r, th);
            REQUIRE(p_upper_t(sys, 2.0, E, r, th) > 0.0);
            REQUIRE(E == Catch::Approx(E_eff<double>(sys, 2.0, r, 3.14159265358979323846 - th)).epsilon(1e-13));
            // E_eff really solves the mass shell: H(E_eff) = -mu^2/2 with pi_r = pi_theta = 0
            State<double> s;
            s.x = {0, r, th, 0};
            s.p = {-E, 0.0, 0.0, 2.0};
            REQUIRE(std::abs(hamiltonian<double>(sys, s.x, s.p) + 0.5) < 1e-12);
        }
}

TEST_CASE("gradient and Hessian of E_eff agree with finite differences", "[m4][potential]") {
    const auto sys = make_sys(0.6, 0.4, -0.5);
    const double L = 1.5, r = 3.0, th = 1.0, h = 1e-4;
    const auto E = [&](double rr, double tt) { return E_eff<double>(sys, L, rr, tt); };
    const EffGradient g = gradient_E_eff(sys, L, r, th);
    const EffHessian H = hessian_E_eff(sys, L, r, th);
    const double fd_r = (E(r + h, th) - E(r - h, th)) / (2 * h);
    const double fd_t = (E(r, th + h) - E(r, th - h)) / (2 * h);
    REQUIRE(g.r == Catch::Approx(fd_r).epsilon(1e-7));
    REQUIRE(g.theta == Catch::Approx(fd_t).epsilon(1e-7));
    const double h2 = 1e-3;  // second differences: eps|E|/h^2 noise ~ 1e-10
    const double fd_rr = (E(r + h2, th) - 2 * E(r, th) + E(r - h2, th)) / (h2 * h2);
    const double fd_tt = (E(r, th + h2) - 2 * E(r, th) + E(r, th - h2)) / (h2 * h2);
    const double fd_rt = (E(r + h2, th + h2) - E(r + h2, th - h2) - E(r - h2, th + h2) + E(r - h2, th - h2)) /
                         (4 * h2 * h2);
    REQUIRE(H.rr == Catch::Approx(fd_rr).epsilon(1e-5));
    REQUIRE(H.thetatheta == Catch::Approx(fd_tt).epsilon(1e-5));
    REQUIRE(H.rtheta == Catch::Approx(fd_rt).epsilon(1e-5));
}

TEST_CASE("Schwarzschild ISCO: r = 6, E = sqrt(8/9), L = sqrt(12) (acceptance, 1e-6)", "[m4][isco]") {
    const auto sys = make_sys(0.0, 0.0, 0.0);
    CircularSearch s;
    s.r_lo = 3.5;
    const auto isco = find_isco(sys, +1, s);
    REQUIRE(isco.has_value());
    REQUIRE(isco->r == Catch::Approx(6.0).epsilon(1e-6));
    REQUIRE(isco->E == Catch::Approx(std::sqrt(8.0 / 9.0)).epsilon(1e-6));
    REQUIRE(isco->L == Catch::Approx(std::sqrt(12.0)).epsilon(1e-6));
}

TEST_CASE("Kerr ISCO matches Bardeen-Press-Teukolsky, a = 0.3, 0.5, 0.9, both senses", "[m4][isco]") {
    for (double a : {0.3, 0.5, 0.9})
        for (int dir : {+1, -1}) {
            const auto sys = make_sys(a, 0.0, 0.0);
            CircularSearch s;
            s.r_lo = 1.0 + std::sqrt(1 - a * a) + 0.02;
            const auto isco = find_isco(sys, dir, s);
            INFO("a=" << a << " dir=" << dir);
            REQUIRE(isco.has_value());
            const double r_bpt = bpt_isco(a, dir);
            REQUIRE(isco->r == Catch::Approx(r_bpt).epsilon(1e-6));
            REQUIRE(isco->E == Catch::Approx(std::sqrt(1 - 2.0 / (3.0 * r_bpt))).epsilon(1e-6));
        }
}

TEST_CASE("Kerr circular orbits: E and L match the closed forms away from the ISCO", "[m4][isco]") {
    for (double a : {0.5, 0.9})
        for (int dir : {+1, -1})
            for (double r : {10.0, 15.0}) {  // outside every ISCO (a=0.9 retrograde ISCO is 8.72)
                const auto sys = make_sys(a, 0.0, 0.0);
                const auto c = equatorial_circular_orbit(sys, r, dir);
                REQUIRE(c.has_value());
                double E, L;
                kerr_circular(a, r, dir, E, L);
                REQUIRE(c->E == Catch::Approx(E).epsilon(1e-9));
                REQUIRE(c->L == Catch::Approx(L).epsilon(1e-9));
                REQUIRE(c->d2E_dr2 > 0.0);  // outside the ISCO: stable
            }
}

TEST_CASE("an equatorial circular orbit from E_eff stays circular over 100 orbits", "[m4][circular]") {
    const double a = 0.5, r0 = 10.0;
    const auto sys = make_sys(a, 0.0, 0.0);
    const auto c = equatorial_circular_orbit(sys, r0, +1);
    REQUIRE(c.has_value());
    State<double> s;
    s.x = {0.0, r0, kHalfPi, 0.0};
    s.p = {mass_shell_p_t(sys, s.x, 0.0, 0.0, c->L), 0.0, 0.0, c->L};
    const Vec8 y0 = pack(s);
    // one orbit in affine time: coordinate period 2 pi (r^1.5 + a), times d tau / d t < 1: use 100 coordinate periods
    const double T = 2 * 3.14159265358979323846 * (std::pow(r0, 1.5) + a);
    DOPRI5 dp;
    dp.rtol = 1e-13;
    dp.atol = 1e-15;
    IntegrationConfig cfg;
    cfg.lambda_max = 100 * T;
    EventConfig ev;
    ev.r_escape = 1e9;
    double dr = 0, dth = 0;
    const OrbitResult res = integrate_orbit(sys, dp, y0, cfg, ev, [&](double, const Vec8& y, double) {
        dr = std::max(dr, std::abs(y(1) - r0));
        dth = std::max(dth, std::abs(y(2) - kHalfPi));
    });
    INFO("max |dr| = " << dr << "  max |dtheta| = " << dth);
    REQUIRE(res.reason == StopReason::MaxLambda);
    REQUIRE(dr < 1e-8);
    REQUIRE(dth < 1e-8);
}

TEST_CASE("turning points of integrated orbits match the roots of R(r) and Theta(theta) (1e-8)",
          "[m4][carter]") {
    for (double qt : {0.0, -0.3}) {
        const auto sys = make_sys(0.5, 0.3, qt);
        State<double> s;
        s.x = {0.0, 9.0, 1.1, 0.0};
        s.p = {mass_shell_p_t(sys, s.x, 0.0, 0.0, 3.5), 0.0, 0.0, 3.5};  // turning point in r AND theta
        const Vec8 y0 = pack(s);
        const Invariants inv = invariants(sys, y0);

        // Roots of R and Theta from E, L, K only (no integration): scan away from the start
        // in the direction where the function is positive, then bisect the sign change.
        const auto other_root = [](auto&& f, double x0, double dx, double x_limit) {
            const double dir = f(x0 + 1e-3 * dx) > 0.0 ? 1.0 : -1.0;
            double x = x0 + 1e-3 * dir * dx;
            while (std::abs(x - x0) < x_limit && f(x) > 0.0) x += dir * dx * 1e-3;
            return *bisect(f, x - dir * dx * 1e-3, x, 1e-15);
        };
        const double r1 = other_root([&](double r) { return carter_R(sys, r, inv); }, 9.0, 1.0, 50.0);
        const double th1 = other_root([&](double t) { return carter_Theta(sys, t, inv); }, 1.1, 0.1, 1.5);

        // Integrate and locate the first p_r and p_theta zero crossings by root-finding on one step.
        DOPRI5 dp;
        dp.rtol = 1e-13;
        dp.atol = 1e-15;
        const auto f = [&](const Vec8& v) { return hamilton_flow(sys, v); };
        IntegrationConfig cfg;
        cfg.lambda_max = 3000;
        EventConfig ev;
        ev.r_escape = 1e9;
        Vec8 prev = y0;
        double prev_h = 0.0, sign_r = 0, sign_t = 0;
        std::optional<double> r_turn, th_turn;
        integrate_orbit(sys, dp, y0, cfg, ev, [&](double, const Vec8& y, double h) {
            if (h > 0.0) {
                if (sign_r == 0) sign_r = y(5) > 0 ? 1 : -1;
                if (sign_t == 0) sign_t = y(6) > 0 ? 1 : -1;
                const auto locate = [&](int comp, double sgn) {
                    const auto g = [&](double hh) { return dp.step(f, prev, hh).y(comp) * sgn; };
                    return *bisect(g, 0.0, h, 1e-15);
                };
                if (!r_turn && y(5) * sign_r < 0) r_turn = dp.step(f, prev, locate(5, sign_r)).y(1);
                if (!th_turn && y(6) * sign_t < 0) th_turn = dp.step(f, prev, locate(6, sign_t)).y(2);
            }
            prev = y;
            prev_h = h;
        });
        (void)prev_h;
        INFO("qt=" << qt << " r1=" << r1 << " th1=" << th1);
        REQUIRE(r_turn.has_value());
        REQUIRE(th_turn.has_value());
        INFO("r_turn=" << *r_turn << " th_turn=" << *th_turn);
        REQUIRE(std::abs(*r_turn - r1) < 1e-8);
        REQUIRE(std::abs(*th_turn - th1) < 1e-8);
    }
}

TEST_CASE("is_minimum: Sylvester criterion on the 2x2 Hessian", "[m4][potential]") {
    REQUIRE(is_minimum({2.0, 0.5, 1.0}));     // det 1.75 > 0, h_rr > 0
    REQUIRE_FALSE(is_minimum({2.0, 2.0, 1.0}));   // det -2 < 0: saddle
    REQUIRE_FALSE(is_minimum({-2.0, 0.0, -1.0})); // maximum
    REQUIRE_FALSE(is_minimum({-1.0, 0.0, 3.0}));  // saddle
    REQUIRE_FALSE(is_minimum({1.0, 1.0, 1.0}));   // det 0: degenerate is not "strictly a minimum"
}

TEST_CASE("equatorial E_eff has a minimum at a stable circular orbit, a maximum-in-r beyond the ISCO",
          "[m4][potential]") {
    const auto sys = make_sys(0.5, 0.0, 0.0);
    const auto stable = equatorial_circular_orbit(sys, 10.0, +1);
    REQUIRE(stable.has_value());
    // gradient vanishes at the orbit (this is the defining equation) and the radial Hessian is positive
    const EffGradient g = gradient_E_eff(sys, stable->L, 10.0, kHalfPi);
    REQUIRE(std::abs(g.r) < 1e-12);
    REQUIRE(std::abs(g.theta) < 1e-12);  // equator: stationary in theta by symmetry
    REQUIRE(hessian_E_eff(sys, stable->L, 10.0, kHalfPi).rr > 0.0);
    // inside the ISCO the circular orbit is radially unstable (a maximum in r)
    const auto unstable = equatorial_circular_orbit(sys, 3.0, +1);
    REQUIRE(unstable.has_value());
    REQUIRE(unstable->d2E_dr2 < 0.0);
}

TEST_CASE("forbidden cells: E_eff, gradient and Hessian are NaN (never a fake zero)", "[m4][potential]") {
    const auto sys = make_sys(0.5, 0.3, 0.0);
    // Inside the inner horizon g^tt > 0 and D can be negative; find such a point by scanning.
    bool found = false;
    for (double r = 0.05; r < 0.6 && !found; r += 0.01)
        for (double th = 0.2; th < 1.5; th += 0.1)
            if (discriminant_D<double>(sys, 8.0, r, th) < 0.0) {
                found = true;
                REQUIRE(std::isnan(E_eff<double>(sys, 8.0, r, th)));
                const EffGradient g = gradient_E_eff(sys, 8.0, r, th);
                REQUIRE(std::isnan(g.r));
                REQUIRE(std::isnan(g.theta));
                REQUIRE(std::isnan(hessian_E_eff(sys, 8.0, r, th).rr));
                REQUIRE(std::isnan(hessian_E_eff(sys, 8.0, r, th).rtheta));
                break;
            }
    REQUIRE(found);  // if this ever fails the scan window must be revisited, not the assertion
}

TEST_CASE("find_isco returns nothing when no stable circular orbit exists in the window", "[m4][isco]") {
    const auto sys = make_sys(0.0, 0.0, 0.0);
    CircularSearch s;
    s.r_hi = 5.5;  // Schwarzschild: every circular orbit with r < 6 is unstable
    s.r_lo = 3.5;
    REQUIRE_FALSE(find_isco(sys, +1, s).has_value());
    REQUIRE_FALSE(equatorial_circular_orbit(sys, 2.5, +1).has_value());  // inside the photon orbit: none
}

TEST_CASE("bisect: bracketing, exact end-point zero, NaN, unbracketed", "[m4][rootfind]") {
    REQUIRE(*bisect([](double x) { return x * x - 2.0; }, 0.0, 2.0) == Catch::Approx(std::sqrt(2.0)).epsilon(1e-13));
    REQUIRE(*bisect([](double x) { return x - 1.0; }, 1.0, 3.0) == 1.0);
    REQUIRE_FALSE(bisect([](double x) { return x * x + 1.0; }, -1.0, 1.0).has_value());
    REQUIRE_FALSE(bisect([](double) { return std::nan(""); }, 0.0, 1.0).has_value());
}

TEST_CASE("charged Kerr-Newman E_eff solves R(r) = 0 at p_r = 0 on the equator (checks the q A_phi sign, a != 0)",
          "[m4][potential]") {
    // At theta = pi/2 with p_r = p_theta = 0: K = (a E - L)^2 and R must vanish (PLAN 1.3):
    //   [(r^2 + a^2) E - a L - q Q r]^2 = Delta (mu^2 r^2 + (L - a E)^2).
    for (double qt : {-0.6, 0.5})
        for (double a : {0.4, 0.8}) {
            const double Q = 0.5;
            const auto sys = make_sys(a, Q, qt);
            for (double r : {2.5, 5.0, 9.0})
                for (double L : {-2.0, 1.5, 3.5}) {
                    const double E = E_eff<double>(sys, L, r, kHalfPi);
                    if (std::isnan(E)) continue;
                    const double Delta = r * r - 2 * r + a * a + Q * Q;
                    const double lhs = std::pow((r * r + a * a) * E - a * L - qt * Q * r, 2);
                    const double rhs = Delta * (r * r + std::pow(L - a * E, 2));
                    INFO("qt=" << qt << " a=" << a << " r=" << r << " L=" << L);
                    REQUIRE(std::abs(lhs - rhs) < 1e-10 * std::max(1.0, std::abs(lhs)));
                }
        }
}
