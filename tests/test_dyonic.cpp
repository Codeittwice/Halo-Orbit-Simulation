// M6c: the dyonic model added through the registry only. P = 0 must reproduce Kerr-Newman exactly;
// the generic suites (test_spacetime_generic, ...) already run on it because they iterate the registry variants.
#include <cmath>
#include <random>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "halo/registry.hpp"

using namespace halo;

TEST_CASE("dyonic KN with P = 0 reproduces Kerr-Newman (metric, inverse, potential)", "[m6c]") {
    const nlohmann::json cfg = {{"a", 0.5}, {"Q", 0.3}, {"P", 0.0}};
    const KerrNewman kn = KerrNewman::from_json(cfg);
    const DyonicKN dy = DyonicKN::from_json(cfg);
    const KNCharge fkn = KNCharge::from_json(cfg);
    const KNDyonic fdy = KNDyonic::from_json(cfg);
    std::mt19937_64 rng(3);
    std::uniform_real_distribution<double> ur(1.5, 9.0), ut(0.2, 2.9);
    for (int i = 0; i < 50; ++i) {
        const Coords x = {0.0, ur(rng), ut(rng), 0.0};
        REQUIRE((dy.g<double>(x) - kn.g<double>(x)).norm() == 0.0);
        REQUIRE((dy.g_inv<double>(x) - kn.g_inv<double>(x)).norm() == 0.0);
        REQUIRE((fdy.A<double>(x) - fkn.A<double>(x)).norm() < 1e-15);
    }
}

TEST_CASE("dyonic metric depends on Q^2 + P^2 only; potential matches the PLAN formula", "[m6c]") {
    const DyonicKN d1 = DyonicKN::from_json({{"a", 0.4}, {"Q", 0.3}, {"P", 0.4}});
    const KerrNewman k = KerrNewman::from_json({{"a", 0.4}, {"Q", 0.5}});  // sqrt(0.09 + 0.16) = 0.5
    const Coords x = {0.0, 3.0, 1.0, 0.0};
    REQUIRE((d1.g<double>(x) - k.g<double>(x)).norm() < 1e-14);
    // A_t = -(Q r + P a cos th)/Sigma, A_phi = (Q r a sin^2 th + P (r^2 + a^2) cos th)/Sigma, by hand
    const double a = 0.4, Q = 0.3, P = 0.4, r = 3.0, th = 1.0;
    const double sig = r * r + a * a * std::cos(th) * std::cos(th);
    const Vec4<double> A = KNDyonic::from_json({{"a", a}, {"Q", Q}, {"P", P}}).A<double>(x);
    REQUIRE(A(0) == Catch::Approx(-(Q * r + P * a * std::cos(th)) / sig).epsilon(1e-14));
    REQUIRE(A(3) == Catch::Approx((Q * r * a * std::sin(th) * std::sin(th) + P * (r * r + a * a) * std::cos(th)) / sig).epsilon(1e-14));
    // the field breaks theta -> pi - theta when P != 0 (A_phi is odd in cos(theta) for the P part)
    const Coords xm = {0.0, 3.0, 3.14159265358979323846 - 1.0, 0.0};
    const Vec4<double> Am = KNDyonic::from_json({{"a", a}, {"Q", 0.0}, {"P", P}}).A<double>(xm);
    const Vec4<double> A0 = KNDyonic::from_json({{"a", a}, {"Q", 0.0}, {"P", P}}).A<double>(x);
    REQUIRE(Am(3) == Catch::Approx(-A0(3)).epsilon(1e-12));
}
