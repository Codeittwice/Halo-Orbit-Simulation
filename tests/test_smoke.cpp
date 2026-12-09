// M0 smoke test: the toolchain, the three dependencies and the skeleton
// headers all work together. No physics is tested here.
#include <catch2/catch_test_macros.hpp>
#include <stdexcept>

#include "halo/concepts.hpp"
#include "halo/registry.hpp"

TEST_CASE("Eigen 4x4 matrices multiply", "[smoke]") {
    halo::Mat4<double> m = halo::Mat4<double>::Identity() * 2.0;
    REQUIRE((m * m)(2, 2) == 4.0);
}

TEST_CASE("nlohmann/json parses a config block", "[smoke]") {
    const auto j = nlohmann::json::parse(R"({"type":"kerr_newman","a2":0.6})");
    REQUIRE(j.at("type").get<std::string>() == "kerr_newman");
    REQUIRE(j.at("a2").get<double>() == 0.6);
}

TEST_CASE("registry is empty at M0 and rejects unknown models", "[smoke]") {
    REQUIRE(halo::spacetime_names().empty());
    REQUIRE(halo::field_names().empty());
    REQUIRE_THROWS_AS(halo::make_spacetime(nlohmann::json{{"type", "nope"}}), std::runtime_error);
}
