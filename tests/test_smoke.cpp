// M0 smoke test: the toolchain, the three dependencies and the skeleton
// headers all work together. No physics is tested here (see test_kerr_newman.cpp).
#include <catch2/catch_test_macros.hpp>

#include "halo/concepts.hpp"

TEST_CASE("Eigen 4x4 matrices multiply", "[smoke]") {
    halo::Mat4<double> m = halo::Mat4<double>::Identity() * 2.0;
    REQUIRE((m * m)(2, 2) == 4.0);
}

TEST_CASE("nlohmann/json parses a config block", "[smoke]") {
    const auto j = nlohmann::json::parse(R"({"type":"kerr_newman","a2":0.6})");
    REQUIRE(j.at("type").get<std::string>() == "kerr_newman");
    REQUIRE(j.at("a2").get<double>() == 0.6);
}
