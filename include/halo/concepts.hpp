// concepts.hpp: the compile-time interfaces every plug-in must satisfy.
// PLAN section 2b. Concepts (not virtual classes) are used because the physics
// is templated on `Scalar` (double, Dual<double>, ...) and virtual functions
// cannot be templates.
#pragma once

#include <array>
#include <concepts>
#include <string_view>
#include <type_traits>
#include <vector>

#include <Eigen/Dense>
#include <nlohmann/json.hpp>

namespace halo {

// A 4x4 matrix of any scalar type. Index order: (t, r, theta, phi) = (0,1,2,3).
template <class Scalar>
using Mat4 = Eigen::Matrix<Scalar, 4, 4>;

// A 4-vector (or covector) of any scalar type, same index order.
template <class Scalar>
using Vec4 = Eigen::Matrix<Scalar, 4, 1>;

// Coordinates x^mu = (t, r, theta, phi).
using Coords = std::array<double, 4>;

// A spacetime supplies the metric and its inverse at a point, a name, and a
// way to build itself from a JSON config block. Coordinates are passed as
// std::array<Scalar,4> so the same code runs with double and dual numbers.
// `example_configs()` lists a few parameter sets; the generic test suite
// (tests/test_spacetime_generic.cpp) runs on each, so a new model gets all the
// generic checks for free.
// Adding a metric = one new header satisfying this concept + one registry line.
template <class S>
concept Spacetime = requires(const S& s, Coords x) {
    { s.template g<double>(x) }     -> std::same_as<Mat4<double>>;
    { s.template g_inv<double>(x) } -> std::same_as<Mat4<double>>;
    { s.name() } -> std::convertible_to<std::string_view>;
    { S::from_json(nlohmann::json{}) } -> std::same_as<S>;
    { S::example_configs() } -> std::same_as<std::vector<nlohmann::json>>;
};

// An electromagnetic field supplies the covector potential A_mu at a point.
// Metric and field are separate objects so any metric can pair with any field.
template <class F>
concept Field = requires(const F& f, Coords x) {
    { f.template A<double>(x) } -> std::same_as<Vec4<double>>;
    { f.name() } -> std::convertible_to<std::string_view>;
    { F::from_json(nlohmann::json{}) } -> std::same_as<F>;
    { F::example_configs() } -> std::same_as<std::vector<nlohmann::json>>;
};

// Optional trait: the spacetime is symmetric under theta -> pi - theta
// (declared with `static constexpr bool has_equatorial_symmetry = true;`).
template <class S>
concept HasEquatorialSymmetry = requires { requires S::has_equatorial_symmetry; };

// Optional capability trait: only separable spacetimes have a Carter constant.
// A model opts in with `static constexpr bool has_carter = true;` and K(), R(),
// Theta(). Generic code checks `if constexpr (HasCarter<S>)`.
template <class S>
concept HasCarter = requires { requires S::has_carter; };

// ---- Integrators (M3) ------------------------------------------------------
// The full phase-space state is 8D: y = (t, r, theta, phi, p_t, p_r, p_theta, p_phi).
using Vec8 = Eigen::Matrix<double, 8, 1>;

// Result of one integrator step.
//   y   : the new state
//   err : scaled error estimate; accept the step if err <= 1. Fixed-step methods
//         return 0.
//   ok  : false if the step could not be computed (e.g. an implicit solve did not converge)
struct StepResult {
    Vec8 y;
    double err = 0.0;
    bool ok = true;
};

// An integrator advances y by h for dy/dlambda = f(y). Adding one = one new header
// satisfying this concept + one registry line. `adaptive` tells the driver whether
// to use err for step-size control; `step_exponent` is 1/(embedded order + 1).
template <class I>
concept Integrator = requires(const I& i, const Vec8& y, double h) {
    { i.step([](const Vec8& v) { return v; }, y, h) } -> std::same_as<StepResult>;
    { i.name() } -> std::convertible_to<std::string_view>;
    { I::from_json(nlohmann::json{}) } -> std::same_as<I>;
    requires std::same_as<std::remove_cv_t<decltype(I::adaptive)>, bool>;
};

}  // namespace halo
