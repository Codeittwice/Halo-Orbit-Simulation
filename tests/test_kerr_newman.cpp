// M1 acceptance tests for kerr_newman.hpp (PLAN section 5, M1).
// Expected values are NOT taken from the program: the limits are textbook
// closed forms written here in a different algebraic shape from the code.
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <random>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "halo/spacetimes/kerr_newman.hpp"

using halo::KerrNewman;
using halo::Mat4;
using halo::SpacetimeParams;

namespace {

constexpr double kPi = 3.14159265358979323846;

KerrNewman make(double a, double Q) { return KerrNewman(SpacetimeParams{1.0, a, Q}); }

std::array<double, 4> point(double r, double theta) { return {0.0, r, theta, 0.0}; }

// |a - b| <= tol * max(1, |a|, |b|)
bool close(double a, double b, double tol) {
    return std::abs(a - b) <= tol * std::max({1.0, std::abs(a), std::abs(b)});
}

}  // namespace

TEST_CASE("g g^-1 = identity at 100 random points, black holes and naked singularities",
          "[kerr_newman][m1]") {
    // Seeded: the test is reproducible. Domain choice (documented, not tuned):
    //  - black hole: r from just outside the outer horizon to 30
    //  - naked:      r from 0.3 to 30 (the ring is at r = 0, theta = pi/2)
    //  - theta in [0.1, pi - 0.1] (the 1/sin^2 terms blow up on the axis)
    std::mt19937_64 rng(20261209);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    double worst_bh = 0.0, worst_naked = 0.0;
    for (int kind = 0; kind < 2; ++kind) {
        const bool naked = (kind == 1);
        for (int i = 0; i < 100; ++i) {
            double a = 0.0, Q = 0.0;
            do {
                a = (naked ? 3.0 : 1.0) * u01(rng);
                Q = (naked ? 3.0 : 1.0) * u01(rng);
            } while (naked ? (a * a + Q * Q < 1.05) : (a * a + Q * Q > 0.95));
            const KerrNewman kn = make(a, Q);
            const double r_min = naked ? 0.3 : kn.r_plus() + 0.05;
            const double r = r_min + (30.0 - r_min) * u01(rng);
            const double theta = 0.1 + (kPi - 0.2) * u01(rng);

            const auto x = point(r, theta);
            const Mat4<double> prod = kn.g<double>(x) * kn.g_inv<double>(x);
            const double err = (prod - Mat4<double>::Identity()).cwiseAbs().maxCoeff();
            (naked ? worst_naked : worst_bh) = std::max(naked ? worst_naked : worst_bh, err);
            INFO("a=" << a << " Q=" << Q << " r=" << r << " theta=" << theta << " err=" << err);
            REQUIRE(err < 1e-12);
        }
    }
    std::cout << "[M1] max |g g^-1 - I|: black holes " << worst_bh << ", naked " << worst_naked
              << "\n";
}

TEST_CASE("Kerr limit (Q = 0) matches the textbook Boyer-Lindquist form", "[kerr_newman][m1]") {
    for (double a : {0.0, 0.3, 0.9, 1.7}) {
        const KerrNewman kn = make(a, 0.0);
        for (double r : {2.5, 4.0, 11.0}) {
            for (double theta : {0.4, 1.0, kPi / 2, 2.2}) {
                const double s2 = std::sin(theta) * std::sin(theta);
                const double Sigma = r * r + a * a * std::cos(theta) * std::cos(theta);
                const double Delta = r * r - 2.0 * r + a * a;
                const auto g = kn.g<double>(point(r, theta));
                // Kerr: g_tt = -(1 - 2Mr/Sigma), g_tphi = -2 M r a sin^2/Sigma,
                // g_phiphi = (r^2 + a^2 + 2 M r a^2 sin^2/Sigma) sin^2.
                REQUIRE(close(g(0, 0), -(1.0 - 2.0 * r / Sigma), 1e-13));
                REQUIRE(close(g(0, 3), -2.0 * r * a * s2 / Sigma, 1e-13));
                REQUIRE(close(g(3, 3), (r * r + a * a + 2.0 * r * a * a * s2 / Sigma) * s2, 1e-13));
                REQUIRE(close(g(1, 1), Sigma / Delta, 1e-13));
                REQUIRE(close(g(2, 2), Sigma, 1e-13));
            }
        }
    }
}

TEST_CASE("Reissner-Nordstrom limit (a = 0) matches the closed form", "[kerr_newman][m1]") {
    for (double Q : {0.2, 0.6, 1.4}) {
        const KerrNewman kn = make(0.0, Q);
        for (double r : {2.5, 5.0, 17.0}) {
            for (double theta : {0.5, 1.2, kPi / 2}) {
                const double f = 1.0 - 2.0 / r + Q * Q / (r * r);
                const double s2 = std::sin(theta) * std::sin(theta);
                const auto g = kn.g<double>(point(r, theta));
                REQUIRE(close(g(0, 0), -f, 1e-13));
                REQUIRE(close(g(1, 1), 1.0 / f, 1e-13));
                REQUIRE(close(g(2, 2), r * r, 1e-13));
                REQUIRE(close(g(3, 3), r * r * s2, 1e-13));
                REQUIRE(g(0, 3) == 0.0);
            }
        }
    }
}

TEST_CASE("Schwarzschild limit (a = Q = 0) matches the closed form", "[kerr_newman][m1]") {
    const KerrNewman kn = make(0.0, 0.0);
    for (double r : {2.5, 6.0, 40.0}) {
        for (double theta : {0.3, 1.0, kPi / 2}) {
            const double f = 1.0 - 2.0 / r;
            const double s2 = std::sin(theta) * std::sin(theta);
            const auto g = kn.g<double>(point(r, theta));
            const auto gi = kn.g_inv<double>(point(r, theta));
            REQUIRE(close(g(0, 0), -f, 1e-13));
            REQUIRE(close(g(1, 1), 1.0 / f, 1e-13));
            REQUIRE(close(g(2, 2), r * r, 1e-13));
            REQUIRE(close(g(3, 3), r * r * s2, 1e-13));
            REQUIRE(close(gi(0, 0), -1.0 / f, 1e-13));
            REQUIRE(close(gi(1, 1), f, 1e-13));
            REQUIRE(close(gi(2, 2), 1.0 / (r * r), 1e-13));
            REQUIRE(close(gi(3, 3), 1.0 / (r * r * s2), 1e-13));
            REQUIRE(gi(0, 3) == 0.0);
        }
    }
}

TEST_CASE("Full KN: g_phiphi equals its alternative form and g_inv equals the matrix inverse",
          "[kerr_newman][m1]") {
    const KerrNewman kn = make(0.8, 0.7);  // naked
    for (double r : {0.5, 1.0, 3.0, 9.0}) {
        for (double theta : {0.4, 1.1, 2.0}) {
            const double a = 0.8, Q = 0.7;
            const double s2 = std::sin(theta) * std::sin(theta);
            const double Sigma = r * r + a * a * std::cos(theta) * std::cos(theta);
            const auto x = point(r, theta);
            const auto g = kn.g<double>(x);
            // Equivalent form: g_phiphi = (r^2 + a^2 + a^2 sin^2 (2Mr - Q^2)/Sigma) sin^2.
            const double gpp = (r * r + a * a + a * a * s2 * (2.0 * r - Q * Q) / Sigma) * s2;
            REQUIRE(close(g(3, 3), gpp, 1e-13));
            // The closed-form inverse of PLAN section 1.2 against a numerical inverse.
            const Mat4<double> numeric = g.inverse();
            const Mat4<double> analytic = kn.g_inv<double>(x);
            const double scale = std::max(1.0, analytic.cwiseAbs().maxCoeff());
            REQUIRE((numeric - analytic).cwiseAbs().maxCoeff() < 1e-10 * scale);
        }
    }
}

TEST_CASE("theta -> pi - theta symmetry of g and g^-1", "[kerr_newman][m1]") {
    static_assert(halo::HasEquatorialSymmetry<KerrNewman>);
    const KerrNewman kn = make(0.8, 0.7);
    for (double r : {0.4, 1.5, 7.0}) {
        for (double theta : {0.2, 0.9, 1.4}) {
            const auto a = kn.g<double>(point(r, theta));
            const auto b = kn.g<double>(point(r, kPi - theta));
            const auto ai = kn.g_inv<double>(point(r, theta));
            const auto bi = kn.g_inv<double>(point(r, kPi - theta));
            REQUIRE((a - b).cwiseAbs().maxCoeff() < 1e-12 * std::max(1.0, a.cwiseAbs().maxCoeff()));
            REQUIRE((ai - bi).cwiseAbs().maxCoeff() < 1e-12 * std::max(1.0, ai.cwiseAbs().maxCoeff()));
        }
    }
}

TEST_CASE("Naked singularity has Delta > 0 everywhere; black hole has horizons",
          "[kerr_newman][m1]") {
    const KerrNewman naked = make(0.8, 0.7);  // a^2 + Q^2 = 1.13 > 1
    REQUIRE(naked.is_naked());
    REQUIRE(std::isnan(naked.r_plus()));
    for (int i = 0; i <= 3000; ++i) {
        const double r = 0.01 * i;  // 0 .. 30
        REQUIRE(naked.Delta<double>(r) > 0.0);
    }

    const KerrNewman bh = make(0.5, 0.3);  // a^2 + Q^2 = 0.34 < 1
    REQUIRE_FALSE(bh.is_naked());
    const double rp = bh.r_plus();
    REQUIRE(rp == Catch::Approx(1.0 + std::sqrt(1.0 - 0.34)).epsilon(1e-14));
    REQUIRE(std::abs(bh.Delta<double>(rp)) < 1e-14);  // horizon: Delta = 0
}
