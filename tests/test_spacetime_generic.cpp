// Generic suite (PLAN section 2b): every registered spacetime and field gets
// these checks for free. A new model adds only its own physics-limit tests.
// Later milestones extend this file: dual-number derivatives vs finite
// differences (M2) and conservation along a sample orbit (M3).
#include <algorithm>
#include <array>
#include <cmath>
#include <random>

#include <catch2/catch_template_test_macros.hpp>
#include <catch2/catch_test_macros.hpp>

#include "halo/registry.hpp"

namespace {
constexpr double kPi = 3.14159265358979323846;
}

// SpacetimeVariant is the list of every registered spacetime type.
TEMPLATE_LIST_TEST_CASE("generic spacetime checks", "[generic][spacetime][m1]",
                        halo::SpacetimeVariant) {
    static_assert(halo::Spacetime<TestType>);
    std::mt19937_64 rng(7);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    for (const auto& cfg : TestType::example_configs()) {
        const TestType s = TestType::from_json(cfg);
        REQUIRE_FALSE(s.name().empty());
        for (int i = 0; i < 50; ++i) {
            // Random point away from the horizon region and the axis.
            const std::array<double, 4> x = {0.0, 2.5 + 27.5 * u01(rng),
                                             0.15 + (kPi - 0.3) * u01(rng), 6.0 * u01(rng)};
            const auto g = s.template g<double>(x);
            const auto gi = s.template g_inv<double>(x);

            // g g^-1 = I
            REQUIRE((g * gi - halo::Mat4<double>::Identity()).cwiseAbs().maxCoeff() < 1e-12);
            // both symmetric
            REQUIRE((g - g.transpose()).cwiseAbs().maxCoeff() == 0.0);
            REQUIRE((gi - gi.transpose()).cwiseAbs().maxCoeff() == 0.0);

            if constexpr (halo::HasEquatorialSymmetry<TestType>) {
                std::array<double, 4> y = x;
                y[2] = kPi - x[2];
                const auto gm = s.template g<double>(y);
                REQUIRE((g - gm).cwiseAbs().maxCoeff() <
                        1e-12 * std::max(1.0, g.cwiseAbs().maxCoeff()));
            }
        }
    }
}

TEMPLATE_LIST_TEST_CASE("generic field checks", "[generic][field][m1]", halo::FieldVariant) {
    static_assert(halo::Field<TestType>);
    std::mt19937_64 rng(11);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    for (const auto& cfg : TestType::example_configs()) {
        const TestType f = TestType::from_json(cfg);
        REQUIRE_FALSE(f.name().empty());
        for (int i = 0; i < 50; ++i) {
            const std::array<double, 4> x = {0.0, 0.5 + 29.5 * u01(rng),
                                             0.15 + (kPi - 0.3) * u01(rng), 6.0 * u01(rng)};
            const auto A = f.template A<double>(x);
            REQUIRE(A.allFinite());
            // The potential of a stationary axisymmetric source has no r, theta components.
            REQUIRE(A(1) == 0.0);
            REQUIRE(A(2) == 0.0);
        }
    }
}

TEST_CASE("registry builds registered models by name and inherits field parameters",
          "[generic][registry][m1]") {
    // The registry lists every model (std::map order); adding a model extends these lists (M6c).
    REQUIRE(halo::spacetime_names() == std::vector<std::string>{"dyonic_kn", "kerr_newman"});
    REQUIRE(halo::field_names() == std::vector<std::string>{"kn_charge", "kn_dyonic"});

    const nlohmann::json st = {{"type", "kerr_newman"}, {"a", 0.8}, {"Q", 0.7}};
    const nlohmann::json fl = {{"type", "kn_charge"}};
    const auto spacetime = halo::make_spacetime(st);
    const auto field = halo::make_field(halo::inherit_params(fl, st));
    REQUIRE(std::holds_alternative<halo::KerrNewman>(spacetime));
    REQUIRE(std::holds_alternative<halo::KNCharge>(field));

    // The field inherited a = 0.8, Q = 0.7: compare with a directly built one.
    const std::array<double, 4> x = {0.0, 2.0, 1.0, 0.0};
    const auto direct = halo::KNCharge(halo::SpacetimeParams{1.0, 0.8, 0.7}).A<double>(x);
    const auto inherited = std::get<halo::KNCharge>(field).A<double>(x);
    REQUIRE((direct - inherited).cwiseAbs().maxCoeff() == 0.0);

    REQUIRE_THROWS_AS(halo::make_spacetime(nlohmann::json{{"type", "nope"}}), std::runtime_error);
    REQUIRE_THROWS_AS(halo::make_field(nlohmann::json{{"type", "nope"}}), std::runtime_error);
}
