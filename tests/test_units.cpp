// M1 tests for units.hpp: the single place where convention knowledge lives.
#include <cmath>
#include <string>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "halo/units.hpp"

using Catch::Matchers::ContainsSubstring;
using nlohmann::json;

TEST_CASE("internal convention: a, Q read directly or as squares", "[units][m1]") {
    const auto p = halo::spacetime_params_from_json(json{{"a", 0.5}, {"Q", -0.3}});
    REQUIRE(p.M == 1.0);
    REQUIRE(p.a == 0.5);
    REQUIRE(p.Q == -0.3);  // sign of Q is kept (it fixes the sign of qQ)

    const auto s = halo::spacetime_params_from_json(json{{"a2", 0.6}, {"Q2", 0.95}});
    REQUIRE(s.a == std::sqrt(0.6));
    REQUIRE(s.Q == std::sqrt(0.95));
}

TEST_CASE("absent a and Q default to 0 (Schwarzschild)", "[units][m1]") {
    const auto p = halo::spacetime_params_from_json(json::object());
    REQUIRE(p.a == 0.0);
    REQUIRE(p.Q == 0.0);
    REQUIRE_FALSE(halo::is_naked_singularity(p));
}

TEST_CASE("bad inputs are refused loudly", "[units][m1]") {
    REQUIRE_THROWS(halo::spacetime_params_from_json(json{{"a", 0.5}, {"a2", 0.25}}));  // both
    REQUIRE_THROWS(halo::spacetime_params_from_json(json{{"a2", -0.1}}));              // negative square
    REQUIRE_THROWS(halo::spacetime_params_from_json(json{{"M", 0.0}}));
    REQUIRE_THROWS(halo::particle_params_from_json(json{{"mu", -1.0}}));
    REQUIRE_THROWS_WITH(halo::spacetime_params_from_json(json{{"convention", "foo"}}),
                        ContainsSubstring("unknown convention"));
}

TEST_CASE("kovar2008 convention is a closed gate until conventions.md is filled",
          "[units][m1]") {
    REQUIRE_THROWS_WITH(
        halo::spacetime_params_from_json(json{{"convention", "kovar2008"}, {"a2", 0.6}}),
        ContainsSubstring("conventions.md"));
    REQUIRE_THROWS_WITH(halo::particle_params_from_json(json{{"convention", "kovar2008"}}),
                        ContainsSubstring("conventions.md"));
}

TEST_CASE("particle parameters", "[units][m1]") {
    const auto p = halo::particle_params_from_json(json{{"qt", -5.0}, {"L", 1.0}});
    REQUIRE(p.qt == -5.0);
    REQUIRE(p.L == 1.0);
    REQUIRE(p.mu == 1.0);
}

TEST_CASE("naked singularity criterion a^2 + Q^2 > M^2", "[units][m1]") {
    REQUIRE(halo::is_naked_singularity({1.0, 0.8, 0.7}));
    REQUIRE_FALSE(halo::is_naked_singularity({1.0, 0.5, 0.3}));
    REQUIRE_FALSE(halo::is_naked_singularity({1.0, 0.6, 0.8}));  // exactly extremal: not naked
}
