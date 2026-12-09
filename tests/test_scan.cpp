// M8 helpers: scalings, Latin hypercube stratification, dotted-path config edits, signature.
#include <cmath>
#include <set>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "halo/scan.hpp"

using namespace halo;

TEST_CASE("sweep scalings map the unit interval to the documented ranges", "[m8]") {
    SweepVar lin{"x", -2, 6, 1, Scale::Lin, false}, lg{"x", 0.01, 1e4, 1, Scale::Log, false},
        sl{"x", 0.01, 1e4, 1, Scale::SymLog, false}, ll{"x", 0.0, 1000, 1, Scale::LinLog, false};
    CHECK(value_from_unit(lin, 0.25) == Catch::Approx(0.0));
    CHECK(value_from_unit(lg, 0.0) == Catch::Approx(0.01));
    CHECK(value_from_unit(lg, 1.0) == Catch::Approx(1e4));
    CHECK(value_from_unit(lg, 0.5) == Catch::Approx(10.0));  // geometric mean of 0.01 and 1e4
    CHECK(value_from_unit(sl, 0.0) == Catch::Approx(-1e4));
    CHECK(value_from_unit(sl, 1.0) == Catch::Approx(1e4));
    CHECK(value_from_unit(sl, 0.25) < 0.0);
    CHECK(value_from_unit(sl, 0.75) == Catch::Approx(-value_from_unit(sl, 0.25)));
    CHECK(value_from_unit(ll, 0.25) == Catch::Approx(0.5));    // linear half: 0..1
    CHECK(value_from_unit(ll, 0.5) == Catch::Approx(1.0));     // knee
    CHECK(value_from_unit(ll, 1.0) == Catch::Approx(1000.0));  // log half: 1..1000
}

TEST_CASE("Latin hypercube: exactly one point per stratum in every dimension; reproducible", "[m8]") {
    const auto p = latin_hypercube(50, 4, 7);
    for (int k = 0; k < 4; ++k) {
        std::set<int> strata;
        for (const auto& pt : p) strata.insert(static_cast<int>(pt[k] * 50));
        CHECK(strata.size() == 50u);
    }
    CHECK(latin_hypercube(50, 4, 7) == p);
    CHECK(latin_hypercube(50, 4, 8) != p);
}

TEST_CASE("dotted-path config edits and the L scaling", "[m8]") {
    nlohmann::json j = {{"spacetime", {{"a", 0.5}}}};
    set_path(j, "spacetime.Q", 2.0);
    set_path(j, "particle.qt", -3.0);
    CHECK(get_path(j, "spacetime.Q") == 2.0);
    CHECK(get_path(j, "particle.qt") == -3.0);
    CHECK(get_path(j, "nope.x", 9.0) == 9.0);
    std::vector<SweepVar> vars = {{"spacetime.Q", 0, 1, 1, Scale::Lin, false}, {"particle.qt", 0, 1, 1, Scale::Lin, false},
                                  {"particle.L", 0, 1, 1, Scale::Lin, true}};
    const auto v = values_from_unit(j, vars, {0.5, 1.0, 1.0});  // Q = 0.5, qt = 1, L = 1 * max(1, 0.5, a = 0.5) = 1
    CHECK(v[2] == Catch::Approx(1.0));
    const auto w = values_from_unit(j, vars, {1.0, 1.0, 1.0});  // Q = 1, qt = 1 -> max(1, 1, 0.5) = 1
    CHECK(w[2] == Catch::Approx(1.0));
    vars[1].hi = 10.0;
    const auto x = values_from_unit(j, vars, {1.0, 1.0, 1.0});  // qt = 10, Q = 1 -> |qt Q| = 10
    CHECK(x[2] == Catch::Approx(10.0));
}
