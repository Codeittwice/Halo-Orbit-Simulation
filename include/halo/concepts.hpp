// concepts.hpp: the compile-time interfaces every plug-in must satisfy.
// PLAN section 2b. Concepts (not virtual classes) are used because the physics
// is templated on `Scalar` (double, Dual<double>, ...) and virtual functions
// cannot be templates.
#pragma once

#include <array>
#include <concepts>
#include <string_view>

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
// way to build itself from a JSON config block.
// Adding a metric = one new header satisfying this concept + one registry line.
template <class S>
concept Spacetime = requires(const S& s, Coords x) {
    { s.template g<double>(x) }     -> std::same_as<Mat4<double>>;
    { s.template g_inv<double>(x) } -> std::same_as<Mat4<double>>;
    { s.name() } -> std::convertible_to<std::string_view>;
    { S::from_json(nlohmann::json{}) } -> std::same_as<S>;
};

// An electromagnetic field supplies the covector potential A_mu at a point.
// Metric and field are separate objects so any metric can pair with any field.
template <class F>
concept Field = requires(const F& f, Coords x) {
    { f.template A<double>(x) } -> std::same_as<Vec4<double>>;
    { f.name() } -> std::convertible_to<std::string_view>;
    { F::from_json(nlohmann::json{}) } -> std::same_as<F>;
};

// Optional capability trait: only separable spacetimes have a Carter constant.
// A model opts in with `static constexpr bool has_carter = true;` and K(), R(),
// Theta(). Generic code checks `if constexpr (HasCarter<S>)`.
template <class S>
concept HasCarter = requires { requires S::has_carter; };

// Integrator concept: filled in at M3 when the first integrator exists.
// A placeholder is declared now so the extension point is visible.
template <class I>
concept Integrator = requires { typename I::integrator_tag; };

}  // namespace halo
