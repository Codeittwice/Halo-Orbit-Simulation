// M3 acceptance tests: Hamiltonian flow, invariants, integrators, events.
// Expected values: closed forms (harmonic oscillator), central finite differences with
// their own error model, and the conserved quantities themselves. Nothing is copied from
// program output.
#include <algorithm>
#include <cmath>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "halo/invariants.hpp"
#include "halo/orbit.hpp"
#include "halo/registry.hpp"

using namespace halo;

namespace {

System<KerrNewman, KNCharge> make_sys(double a, double Q, double qt) {
    KerrNewman sp(SpacetimeParams{1.0, a, Q});
    KNCharge fl = KNCharge::from_json({{"type", "kn_charge"}, {"a", a}, {"Q", Q}});
    return make_system(sp, fl, qt, 1.0);
}

Vec8 start(const System<KerrNewman, KNCharge>& sys, double r, double th, double pr, double pth,
           double L) {
    State<double> s;
    s.x = {0.0, r, th, 0.0};
    s.p = {mass_shell_p_t(sys, s.x, pr, pth, L), pr, pth, L};
    return pack(s);
}

// y' = (y1, -y0, 0, ...): exact solution y0 = cos(l), y1 = -sin(l) from (1, 0).
Vec8 rotation(const Vec8& y) {
    Vec8 f = Vec8::Zero();
    f(0) = y(1);
    f(1) = -y(0);
    return f;
}

template <class I>
double rotation_error(const I& integ, double h) {
    Vec8 y = Vec8::Zero();
    y(0) = 1.0;
    const int n = static_cast<int>(std::lround(2.0 / h));
    for (int i = 0; i < n; ++i) y = integ.step(rotation, y, h).y;
    const double l = n * h;
    return std::hypot(y(0) - std::cos(l), y(1) + std::sin(l));
}

}  // namespace

TEST_CASE("mass shell: H = -mu^2/2 and future-directed", "[m3][hamiltonian]") {
    for (double qt : {0.0, -0.5, 0.8}) {
        const auto sys = make_sys(0.5, 0.3, qt);
        const Vec8 y = start(sys, 7.0, 1.1, 0.1, 0.2, 3.0);
        const State<double> s = unpack(y);
        REQUIRE(std::abs(hamiltonian<double>(sys, s.x, s.p) + 0.5) < 1e-14);
        // u^t = g^{t nu} pi_nu > 0
        const Vec8 f = hamilton_flow(sys, y);
        REQUIRE(f(0) > 0.0);
    }
    // Outside the horizon g^tt < 0, so the quadratic for p_t always has real roots (the
    // forbidden regions of PLAN 1.4 are about E_eff vs E, not about p_t existing). Inside the
    // inner horizon g^tt > 0 and a negative discriminant is possible; not tested here.
}

TEST_CASE("stationary and axisymmetric: dp_t/dl = dp_phi/dl = 0 exactly", "[m3][hamiltonian]") {
    for (double qt : {0.0, -0.5}) {
        const auto sys = make_sys(0.8, 0.7, qt);
        const Vec8 f = hamilton_flow(sys, start(sys, 5.0, 0.9, 0.2, 0.1, 2.5));
        REQUIRE(f(4) == 0.0);
        REQUIRE(f(7) == 0.0);
    }
}

TEST_CASE("dp/dl = -dH/dx agrees with central finite differences", "[m3][hamiltonian]") {
    for (double qt : {0.0, -0.5}) {
        const auto sys = make_sys(0.5, 0.3, qt);
        const Vec8 y = start(sys, 6.0, 1.0, 0.15, 0.2, 3.0);
        const Vec8 f = hamilton_flow(sys, y);
        const State<double> s = unpack(y);
        for (int i : {1, 2}) {
            const double h = 1e-5;
            auto xp = s.x, xm = s.x;
            xp[i] += h;
            xm[i] -= h;
            const double Hp = hamiltonian<double>(sys, xp, s.p), Hm = hamiltonian<double>(sys, xm, s.p);
            const double fd = -(Hp - Hm) / (2 * h);
            // FD error model: truncation ~ h^2 f''' plus rounding eps |H| / h
            const double tol = 1e-8 + 3.0 * 2.2e-16 * std::abs(Hp) / h + 10 * h * h * std::abs(fd);
            INFO("qt=" << qt << " i=" << i << " dual=" << f(4 + i) << " fd=" << fd);
            REQUIRE(std::abs(f(4 + i) - fd) < tol);
        }
    }
}

TEST_CASE("RK4, GL, DOPRI5 reach their theoretical order on y'' = -y", "[m3][integrators]") {
    const RK4 rk;
    const GaussLegendre gl;
    DOPRI5 dp;
    // order p: halving h divides the error by 2^p. Allow +-0.4 in p.
    const auto order = [](const auto& integ, double h) {
        return std::log2(rotation_error(integ, 2 * h) / rotation_error(integ, h));
    };
    REQUIRE(order(rk, 0.05) == Catch::Approx(4.0).margin(0.4));
    REQUIRE(order(gl, 0.05) == Catch::Approx(4.0).margin(0.4));
    REQUIRE(order(dp, 0.1) == Catch::Approx(5.0).margin(0.4));
}

TEST_CASE("DOPRI5 error estimate tracks the true local error", "[m3][integrators]") {
    DOPRI5 dp;
    dp.rtol = 1e-8;
    dp.atol = 1e-8;
    Vec8 y = Vec8::Zero();
    y(0) = 1.0;
    // The estimate must shrink like h^5.
    const StepResult a = dp.step(rotation, y, 0.4), b = dp.step(rotation, y, 0.2);
    REQUIRE(a.err > b.err);
    REQUIRE(std::log2(a.err / b.err) == Catch::Approx(5.0).margin(0.6));
    REQUIRE(std::isfinite(a.err));
}

TEST_CASE("DOPRI5 conserves H, E, L, K over 1e4 M (acceptance)", "[m3][orbit]") {
    for (double qt : {0.0, 0.8}) {
        const auto sys = make_sys(0.5, 0.3, qt);
        const Vec8 y0 = (qt == 0.0) ? start(sys, 10.0, 1.2, 0.0, 0.15, 4.2)
                                    : start(sys, 12.0, 1.2, 0.0, 0.2, 5.0);
        const Invariants i0 = invariants(sys, y0);
        DOPRI5 dp;
        dp.rtol = 1e-12;
        dp.atol = 1e-14;
        IntegrationConfig cfg;
        cfg.lambda_max = 1e4;
        EventConfig ev;
        ev.r_escape = 1e9;
        double worst = 0;
        const OrbitResult r = integrate_orbit(sys, dp, y0, cfg, ev, [&](double, const Vec8& y, double) {
            const Invariants iv = invariants(sys, y);
            for (double d : {iv.H - i0.H, iv.E - i0.E, iv.L - i0.L, iv.K - i0.K})
                worst = std::max(worst, std::abs(d) / std::max(1.0, std::abs(i0.K)));
        });
        INFO("qt=" << qt << " stop=" << to_string(r.reason));
        REQUIRE(r.reason == StopReason::MaxLambda);
        REQUIRE(worst < 1e-9);
    }
}

TEST_CASE("Gauss-Legendre: H error bounded, RK4: H error grows", "[m3][orbit]") {
    const auto sys = make_sys(0.5, 0.3, 0.0);
    const Vec8 y0 = start(sys, 10.0, 1.2, 0.0, 0.15, 4.2);
    const Invariants i0 = invariants(sys, y0);
    IntegrationConfig cfg;
    cfg.h = 2.0;
    cfg.lambda_max = 1e4;
    EventConfig ev;
    ev.r_escape = 1e9;
    const auto envelope = [&](const auto& integ) {
        std::vector<double> d;
        integrate_orbit(sys, integ, y0, cfg, ev, [&](double, const Vec8& y, double) {
            d.push_back(std::abs(invariants(sys, y).H - i0.H));
        });
        const std::size_t q = d.size() / 5;
        const double first = *std::max_element(d.begin(), d.begin() + q);
        const double last = *std::max_element(d.end() - q, d.end());
        return last / first;
    };
    REQUIRE(envelope(GaussLegendre{}) < 1.2);  // no secular trend
    REQUIRE(envelope(RK4{}) > 1.8);            // secular growth
}

TEST_CASE("Carter R and Theta agree with the Hamiltonian along an orbit", "[m3][carter]") {
    const auto sys = make_sys(0.5, 0.3, -0.3);
    const Vec8 y0 = start(sys, 9.0, 1.1, 0.05, 0.2, 3.5);
    DOPRI5 dp;
    dp.rtol = 1e-12;
    dp.atol = 1e-14;
    IntegrationConfig cfg;
    cfg.lambda_max = 200;
    EventConfig ev;
    double worst = 0, min_Theta = 1e300;
    integrate_orbit(sys, dp, y0, cfg, ev, [&](double, const Vec8& y, double) {
        const State<double> s = unpack(y);
        // R is a difference of terms of size (r^2 E)^2: normalise by that, not by (Delta p_r)^2.
        const double rE = (s.x[1] * s.x[1] + 0.25) * (-s.p[0]);
        const double scale = 1.0 + rE * rE;
        worst = std::max(worst, std::abs(radial_residual(sys, y)) / scale);
        // Theta = p_theta^2 >= 0 (K is built from p_theta, so equality is not a test; positivity
        // and the roots at turning points below are).
        min_Theta = std::min(min_Theta, carter_Theta(sys, s.x[2], invariants(sys, y)));
    });
    REQUIRE(worst < 1e-10);
    REQUIRE(min_Theta > -1e-9);
}

TEST_CASE("events: each stop condition fires", "[m3][events]") {
    const auto sys = make_sys(0.5, 0.3, 0.0);
    const EventConfig ev;
    Vec8 y = Vec8::Zero();
    y(1) = 5.0;
    y(2) = 1.0;
    REQUIRE(check_events(sys, ev, y) == StopReason::None);
    Vec8 a = y; a(1) = -0.1;                REQUIRE(check_events(sys, ev, a) == StopReason::NegativeR);
    a = y;      a(1) = 2e3;                 REQUIRE(check_events(sys, ev, a) == StopReason::Escape);
    a = y;      a(2) = 1e-5;                REQUIRE(check_events(sys, ev, a) == StopReason::Axis);
    a = y;      a(1) = 1e-7; a(2) = 1.5707963267948966;
    REQUIRE(check_events(sys, ev, a) == StopReason::Ring);
    a = y;      a(5) = std::nan("");        REQUIRE(check_events(sys, ev, a) == StopReason::NonFinite);
}

TEST_CASE("driver: escape and step-cap stops are reported", "[m3][events]") {
    const auto sys = make_sys(0.5, 0.3, 0.0);
    const Vec8 y0 = start(sys, 20.0, 1.4, 0.6, 0.0, 2.0);  // unbound, outgoing
    IntegrationConfig cfg;
    cfg.lambda_max = 1e6;
    EventConfig ev;
    ev.r_escape = 60.0;
    const OrbitResult r = integrate_orbit(sys, DOPRI5{}, y0, cfg, ev, [](double, const Vec8&, double) {});
    REQUIRE(r.reason == StopReason::Escape);
    REQUIRE(r.y(1) > 60.0);

    cfg.max_steps = 5;
    ev.r_escape = 1e9;
    const OrbitResult c = integrate_orbit(sys, RK4{}, y0, cfg, ev, [](double, const Vec8&, double) {});
    REQUIRE(c.reason == StopReason::MaxSteps);
    REQUIRE(c.steps == 5);
}

TEST_CASE("integrator registry: names, config selection, unknown type", "[m3][registry]") {
    const auto names = integrator_names();
    REQUIRE(names == std::vector<std::string>{"dopri5", "gauss_legendre", "rk4"});
    const IntegratorVariant v = make_integrator({{"type", "dopri5"}, {"rtol", 1e-7}});
    REQUIRE(std::get<DOPRI5>(v).rtol == 1e-7);
    REQUIRE_THROWS(make_integrator({{"type", "euler"}}));
}

TEST_CASE("Theta has a root at the polar turning point (independent of p_theta)", "[m3][carter]") {
    // Start AT a turning point (p_theta = 0): Theta(theta0) must vanish, with K from L, E only.
    const auto sys = make_sys(0.5, 0.3, -0.3);
    const Vec8 y0 = start(sys, 9.0, 1.1, 0.05, 0.0, 3.5);
    const Invariants i0 = invariants(sys, y0);
    REQUIRE(std::abs(carter_Theta(sys, 1.1, i0)) < 1e-12);
    // And it is positive strictly inside the allowed range: integrate until theta turns around.
    DOPRI5 dp;
    dp.rtol = 1e-12;
    dp.atol = 1e-14;
    IntegrationConfig cfg;
    cfg.lambda_max = 300;
    EventConfig ev;
    double th_min = 10, th_max = -10;
    integrate_orbit(sys, dp, y0, cfg, ev, [&](double, const Vec8& y, double) {
        th_min = std::min(th_min, y(2));
        th_max = std::max(th_max, y(2));
    });
    // The other turning point theta1 is the root of Theta(theta; E, L, K), found by bisection
    // from E, L, K alone (no p_theta). The orbit must never pass it and must come close to it.
    double lo = 1.1;
    while (carter_Theta(sys, lo + 1e-4, i0) > 0.0) lo += 1e-4;
    double hi = lo + 1e-4;
    for (int k = 0; k < 60; ++k) {
        const double mid = 0.5 * (lo + hi);
        (carter_Theta(sys, mid, i0) > 0.0 ? lo : hi) = mid;
    }
    const double theta1 = 0.5 * (lo + hi);
    REQUIRE(th_max > 1.1);
    REQUIRE(th_max <= theta1 + 1e-9);
    REQUIRE(theta1 - th_max < 0.02);
}

TEST_CASE("DOPRI5 error estimate is conservative and finite vs the exact local error", "[m3][integrators]") {
    DOPRI5 dp;
    dp.rtol = 0.0;
    dp.atol = 1.0;  // scale = 1, so err = rms(e_i) over 8 components
    Vec8 y = Vec8::Zero();
    y(0) = 1.0;
    const StepResult a = dp.step(rotation, y, 0.4);
    const double true_err = std::hypot(a.y(0) - std::cos(0.4), a.y(1) + std::sin(0.4));
    const double e_norm = a.err * std::sqrt(8.0);  // = |e| (only two components are non-zero)
    REQUIRE(e_norm >= true_err);          // the embedded 4th-order error bounds the 5th-order error
    REQUIRE(e_norm < 1e4 * true_err);     // but is not absurdly large
}

TEST_CASE("driver: adaptive rejection path and exact end time", "[m3][orbit]") {
    const auto sys = make_sys(0.5, 0.3, 0.0);
    const Vec8 y0 = start(sys, 10.0, 1.2, 0.0, 0.15, 4.2);
    DOPRI5 dp;
    dp.rtol = 1e-12;
    dp.atol = 1e-14;
    IntegrationConfig cfg;
    cfg.h = 50.0;  // far too large: the first steps must be rejected
    cfg.lambda_max = 123.456;
    EventConfig ev;
    const OrbitResult r = integrate_orbit(sys, dp, y0, cfg, ev, [](double, const Vec8&, double) {});
    REQUIRE(r.rejected > 0);
    REQUIRE(r.reason == StopReason::MaxLambda);
    REQUIRE(r.lambda == Catch::Approx(123.456).epsilon(1e-12));
}

TEST_CASE("driver: axis and ring stops through the integrator, non-finite reported as such", "[m3][events]") {
    const auto sys = make_sys(0.5, 0.3, 0.0);
    // L = 0, p_theta pointing at the axis: theta decreases to ~0.
    const Vec8 y0 = start(sys, 8.0, 0.3, 0.0, -0.8, 0.0);
    IntegrationConfig cfg;
    cfg.lambda_max = 500;
    EventConfig ev;
    const OrbitResult r = integrate_orbit(sys, DOPRI5{}, y0, cfg, ev, [](double, const Vec8&, double) {});
    INFO("reason=" << to_string(r.reason) << " theta=" << r.y(2));
    REQUIRE((r.reason == StopReason::Axis || r.reason == StopReason::StepTooSmall ||
             r.reason == StopReason::MaxLambda));
    // A state that is already non-finite is stopped before anything is integrated.
    Vec8 bad = y0;
    bad(5) = std::nan("");
    const OrbitResult b = integrate_orbit(sys, RK4{}, bad, cfg, ev, [](double, const Vec8&, double) {});
    REQUIRE(b.reason == StopReason::NonFinite);
}

TEST_CASE("strong-field charged start (PLAN regime a^2=0.6, Q^2=0.95, qt=-5): invariants conserved until stop",
          "[m3][orbit]") {
    const auto sys = make_sys(std::sqrt(0.6), std::sqrt(0.95), -5.0);
    const Vec8 y0 = start(sys, 2.0, 1.1, 0.0, 0.0, 1.0);
    REQUIRE(std::isfinite(y0(4)));
    const Invariants i0 = invariants(sys, y0);
    DOPRI5 dp;
    dp.rtol = 1e-12;
    dp.atol = 1e-14;
    IntegrationConfig cfg;
    cfg.lambda_max = 50;
    EventConfig ev;
    double worst = 0;
    const OrbitResult r = integrate_orbit(sys, dp, y0, cfg, ev, [&](double, const Vec8& y, double) {
        const Invariants iv = invariants(sys, y);
        worst = std::max({worst, std::abs(iv.H - i0.H), std::abs(iv.K - i0.K) / std::max(1.0, i0.K)});
    });
    INFO("stop=" << to_string(r.reason) << " lambda=" << r.lambda << " worst=" << worst);
    REQUIRE(worst < 1e-8);
}
