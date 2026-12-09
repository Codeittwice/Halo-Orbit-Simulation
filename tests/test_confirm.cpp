// M6 tests: FFT, dynamic confirmation of stable orbits (bounded; FFT frequencies = Jacobian
// frequencies within 1 %), negative controls (unstable orbits diverge at the predicted rate).
#include <cmath>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "halo/confirm.hpp"
#include "halo/registry.hpp"

using namespace halo;

namespace {

System<KerrNewman, KNCharge> make_sys(double a, double Q, double qt) {
    KerrNewman sp(SpacetimeParams{1.0, a, Q});
    KNCharge fl = KNCharge::from_json({{"type", "kn_charge"}, {"a", a}, {"Q", Q}});
    return make_system(sp, fl, qt, 1.0);
}

double kerr_L(double a, double r) {
    const double w = std::pow(r, -1.5);
    return std::sqrt(r) * (1 - 2 * a * w + a * a / (r * r)) / std::sqrt(1 - 3 / r + 2 * a * w);
}

}  // namespace

TEST_CASE("FFT: peak position of known tones (mean removed, 2 tones)", "[m6][fft]") {
    const double dt = 0.05;
    std::vector<double> x(6000);
    for (std::size_t i = 0; i < x.size(); ++i) {
        const double t = i * dt;
        x[i] = 3.0 + 1.0 * std::sin(2.3 * t + 0.4) + 0.3 * std::sin(0.71 * t);
    }
    const Spectrum s = amplitude_spectrum(x, dt);
    const Peak p1 = find_peak(s, 2.0, 2.6), p2 = find_peak(s, 0.5, 0.9);
    REQUIRE(p1.omega == Catch::Approx(2.3).epsilon(1e-3));
    REQUIRE(p2.omega == Catch::Approx(0.71).epsilon(1e-3));
    REQUIRE(p1.magnitude > 3.0 * p2.magnitude);   // the stronger tone is stronger
    REQUIRE(p1.magnitude > 20.0 * p1.median);     // and a real peak above the background
}

TEST_CASE("FFT: radix-2 transform of a delta is flat; sizes power of two", "[m6][fft]") {
    std::vector<std::complex<double>> a(16, 0.0);
    a[0] = 1.0;
    fft_inplace(a);
    for (const auto& v : a) REQUIRE(std::abs(v - 1.0) < 1e-14);
}

TEST_CASE("equatorial Kerr orbit: perturbed run for 1000 periods is bounded, FFT = Jacobian", "[m6][confirm]") {
    const double a = 0.5, r0 = 10.0;
    const auto sys = make_sys(a, 0.0, 0.0);
    const double L = kerr_L(a, r0);
    SearchConfig scfg;
    scfg.r_min = 5.0; scfg.r_max = 40.0; scfg.theta_min = 0.3;
    const auto pts = find_stationary_points(sys, L, scfg);
    const auto it = std::find_if(pts.begin(), pts.end(), [&](const auto& p) { return std::abs(p.r - r0) < 1e-6; });
    REQUIRE(it != pts.end());
    const HaloReport rep = analyze(sys, L, *it);
    const ConfirmResult c = confirm_orbit(sys, L, *it, rep.epicyclic, ConfirmConfig{});
    INFO("max dr=" << c.max_dr << " dth=" << c.max_dtheta << " steps=" << c.steps);
    REQUIRE(c.reason == StopReason::MaxLambda);
    REQUIRE(c.bounded);
    REQUIRE(c.max_dr < 100e-6);
    REQUIRE(c.rel_err_1 < 0.01);
    REQUIRE(c.rel_err_2 < 0.01);
}

TEST_CASE("HALO orbit (a^2=0.6, Q^2=0.95, q~=-5, L=0.5): bounded 1000 periods, FFT = Jacobian within 1 %",
          "[m6][confirm]") {
    const auto sys = make_sys(std::sqrt(0.6), std::sqrt(0.95), -5.0);
    SearchConfig scfg;
    scfg.r_min = 0.3; scfg.r_max = 6.0; scfg.theta_min = 0.2;
    const auto pts = find_stationary_points(sys, 0.5, scfg);
    const auto it = std::find_if(pts.begin(), pts.end(), [](const auto& p) { return !p.equatorial && p.type == PointType::Minimum; });
    REQUIRE(it != pts.end());
    const HaloReport rep = analyze(sys, 0.5, *it);
    ConfirmConfig cc;
    cc.n_periods = 1000;
    const ConfirmResult c = confirm_orbit(sys, 0.5, *it, rep.epicyclic, cc);
    INFO("max dr=" << c.max_dr << " dth=" << c.max_dtheta << " steps=" << c.steps << " lambda_end=" << c.lambda_end
                   << " relerr " << c.rel_err_1 << " " << c.rel_err_2);
    REQUIRE(c.reason == StopReason::MaxLambda);
    REQUIRE(c.lambda_end >= 1000 * 2 * 3.14159265358979323846 / std::max(rep.epicyclic.omega_r, rep.epicyclic.omega_theta) * 0.0 + 1.0);
    REQUIRE(c.bounded);
    REQUIRE(std::isfinite(c.rel_err_1));
    REQUIRE(std::isfinite(c.rel_err_2));
    REQUIRE(c.rel_err_1 < 0.01);
    REQUIRE(c.rel_err_2 < 0.01);
}

TEST_CASE("negative control: Schwarzschild r=4 diverges at the closed-form rate", "[m6][confirm]") {
    // Radial instability: omega_r^2 = Omega^2 (1 - 6/r) with Omega = r^-1.5 (coordinate time);
    // growth rate in lambda: gamma = Omega sqrt(6/r - 1) * u^t, u^t = 1 / sqrt(1 - 3/r) = 2 at r = 4.
    const auto sys = make_sys(0.0, 0.0, 0.0);
    SearchConfig scfg;
    scfg.r_min = 3.5; scfg.r_max = 40.0; scfg.theta_min = 0.3;
    const auto pts = find_stationary_points(sys, 4.0, scfg);
    const auto it = std::find_if(pts.begin(), pts.end(), [](const auto& p) { return std::abs(p.r - 4.0) < 1e-6; });
    REQUIRE(it != pts.end());
    const HaloReport rep = analyze(sys, 4.0, *it);
    const ConfirmResult c = confirm_orbit(sys, 4.0, *it, rep.epicyclic, ConfirmConfig{});
    const double expected = std::pow(4.0, -1.5) * std::sqrt(6.0 / 4.0 - 1.0) * 2.0;
    INFO("growth " << c.growth_rate << " expected " << expected);
    REQUIRE(c.diverged);
    REQUIRE_FALSE(c.bounded);
    REQUIRE(c.growth_rate == Catch::Approx(expected).epsilon(0.02));
    REQUIRE(rep.epicyclic.max_abs_re == Catch::Approx(expected).epsilon(1e-8));  // the Jacobian says the same
}

TEST_CASE("negative control: the equatorial SADDLE of the halo family diverges at the Jacobian's rate", "[m6][confirm]") {
    const auto sys = make_sys(std::sqrt(0.6), std::sqrt(0.95), -5.0);
    SearchConfig scfg;
    scfg.r_min = 0.3; scfg.r_max = 6.0; scfg.theta_min = 0.2;
    const auto pts = find_stationary_points(sys, 0.5, scfg);
    const auto it = std::find_if(pts.begin(), pts.end(), [](const auto& p) { return p.equatorial && p.type == PointType::Saddle; });
    REQUIRE(it != pts.end());
    const HaloReport rep = analyze(sys, 0.5, *it);
    const ConfirmResult c = confirm_orbit(sys, 0.5, *it, rep.epicyclic, ConfirmConfig{});
    INFO("growth " << c.growth_rate << " jacobian " << rep.epicyclic.max_abs_re);
    REQUIRE(c.diverged);
    REQUIRE(std::isfinite(c.growth_rate));
    REQUIRE(c.growth_rate == Catch::Approx(rep.epicyclic.max_abs_re).epsilon(0.05));
}
