// M6b tests: force balance (PLAN 4b). Independent references: static charge in Reissner-Nordstrom
// (like charges repel), Kepler omega in Kerr, and the cross-check against the E_eff halo finder.
#include <cmath>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "halo/force_balance.hpp"
#include "halo/halo_finder.hpp"
#include "halo/registry.hpp"

using namespace halo;

namespace {
KerrNewman make_sp(double a, double Q) { return KerrNewman(SpacetimeParams{1.0, a, Q}); }
KNCharge make_fl(double a, double Q) { return KNCharge::from_json({{"type", "kn_charge"}, {"a", a}, {"Q", Q}}); }
}  // namespace

TEST_CASE("Lorentz sign: static charge in Reissner-Nordstrom balances with LIKE charges (repulsion)", "[m6b]") {
    // omega = 0, equator, a = 0: A_r = 0  =>  qt = (M - Q^2/r) / (Q sqrt(f)),  f = 1 - 2M/r + Q^2/r^2.
    const double Q = 0.5, r = 4.0;
    const double f = 1 - 2 / r + Q * Q / (r * r);
    const double qt = (1.0 - Q * Q / r) / (Q * std::sqrt(f));
    REQUIRE(qt > 0.0);  // same sign as Q (A_t = -Q r / Sigma, Q > 0): like charges repel
    const BalanceTerms t = balance_terms(make_sp(0.0, Q), make_fl(0.0, Q), r, 1.5707963267948966, 0.0, qt);
    REQUIRE(t.timelike);
    CHECK(t.A_r() == Catch::Approx(0.0).margin(1e-12));
    CHECK(t.grav_r < 0.0);     // gravity pulls inward
    CHECK(t.lorentz_r > 0.0);  // like-charge repulsion pushes outward
    CHECK(t.A_theta() == Catch::Approx(0.0).margin(1e-14));  // equatorial symmetry
    // the opposite sign of the charge does not balance
    const BalanceTerms bad = balance_terms(make_sp(0.0, Q), make_fl(0.0, Q), r, 1.5707963267948966, 0.0, -qt);
    CHECK(std::abs(bad.A_r()) > 0.1);
}

TEST_CASE("neutral equatorial Kerr: A_r = 0 at the Kepler omega, nonzero elsewhere", "[m6b]") {
    const double a = 0.5, r = 10.0;
    const double omega = 1.0 / (std::pow(r, 1.5) + a);
    const auto sp = make_sp(a, 0.0);
    const auto fl = make_fl(a, 0.0);
    CHECK(balance_terms(sp, fl, r, 1.5707963267948966, omega, 0.0).A_r() == Catch::Approx(0.0).margin(1e-12));
    CHECK(std::abs(balance_terms(sp, fl, r, 1.5707963267948966, 1.05 * omega, 0.0).A_r()) > 1e-4);
}

TEST_CASE("non-timelike omega is flagged and gives no balance", "[m6b]") {
    const BalanceTerms t = balance_terms(make_sp(0.0, 0.0), make_fl(0.0, 0.0), 10.0, 1.5707963267948966, 5.0, 0.0);
    CHECK_FALSE(t.timelike);
}

TEST_CASE("cross-check: the HALO minimum of the E_eff finder satisfies A_r = A_theta = 0, and solve_balance finds it back",
          "[m6b][crosscheck]") {
    const double a = std::sqrt(0.6), Q = std::sqrt(0.95), qt = -5.0, L = 0.5;
    const auto sp = make_sp(a, Q);
    const auto fl = make_fl(a, Q);
    const auto sys = make_system(sp, fl, qt, 1.0);
    SearchConfig cfg;
    cfg.r_min = 0.3; cfg.r_max = 6.0; cfg.theta_min = 0.2;
    const auto pts = find_stationary_points(sys, L, cfg);
    REQUIRE(pts.size() >= 2);
    for (const auto& p : pts) {  // halo minimum AND the equatorial saddle: all are circular orbits
        const double w = omega_from_E_L(sys, L, p.E, p.r, p.theta);
        const BalanceTerms t = balance_terms(sp, fl, p.r, p.theta, w, qt);
        REQUIRE(t.timelike);
        const double scale = std::abs(t.grav_r) + std::abs(t.lorentz_r) + std::abs(t.grav_theta) + std::abs(t.lorentz_theta);
        INFO("r=" << p.r << " theta=" << p.theta << " A_r=" << t.A_r() << " A_th=" << t.A_theta() << " scale=" << scale);
        CHECK(std::abs(t.A_r()) / scale < 1e-9);
        CHECK(std::abs(t.A_theta()) / scale < 1e-9);
        if (!p.equatorial) {  // reverse: solve for (omega, qt) at the orbit's position, must contain the pair
            const auto sols = solve_balance(sp, fl, p.r, p.theta);
            bool found = false;
            for (const auto& s : sols)
                if (std::abs(s.omega - w) < 1e-8 * std::max(1.0, std::abs(w)) && std::abs(s.qt - qt) < 1e-7) found = true;
            INFO("solutions: " << sols.size());
            CHECK(found);
        }
    }
}
