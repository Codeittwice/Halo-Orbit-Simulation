// dual.hpp: forward-mode automatic differentiation (PLAN section 3.2).
//
// A Dual<T> carries a value v and a derivative d. Every arithmetic operation
// updates both, using the usual calculus rules, so evaluating any function on
// a Dual returns f(x) AND f'(x) in one pass, exact to rounding error. No
// finite-difference step size, no hand-coded derivative.
//
//   Dual<double> x(3.0, 1.0);   // "x = 3, and dx/dx = 1"
//   auto y = sin(x * x);        // y.v = sin(9),  y.d = cos(9) * 2 * 3
//
// Nesting gives second derivatives: Dual<Dual<double>> carries f, f', f' and f''.
// See docs/explain/dual.md for the picture and the worked example.
#pragma once

#include <cmath>
#include <type_traits>

#include <Eigen/Core>

namespace halo {

template <class T> struct Dual;
template <class T> struct is_dual : std::false_type {};
template <class T> struct is_dual<Dual<T>> : std::true_type {};
template <class T> inline constexpr bool is_dual_v = is_dual<T>::value;

template <class T>
struct Dual {
    static_assert(!std::is_integral_v<T>,
                  "Dual<int> would silently truncate values and derivatives: use double");

    T v;  // value
    T d;  // derivative with respect to the seeded variable

    Dual() : v(0.0), d(0.0) {}
    // A constant: derivative 0. Explicit when T is itself a Dual, so a plain Dual<double>
    // can NOT be silently lifted into nested (second-derivative) code as a constant, which
    // would drop its derivative from the outer level.
    explicit(is_dual_v<T>) Dual(const T& value) : v(value), d(0.0) {}
    // A plain number is also a constant. Needed when T is itself a Dual, so that
    // `nested * 2.0` needs only one implicit conversion.
    template <class U, class = std::enable_if_t<std::is_arithmetic_v<U>>>
    Dual(U c) : v(T(static_cast<double>(c))), d(0.0) {}
    Dual(const T& value, const T& deriv) : v(value), d(deriv) {}

    // Compound assignment (Eigen's matrix products use these).
    Dual& operator+=(const Dual& o) { v += o.v; d += o.d; return *this; }
    Dual& operator-=(const Dual& o) { v -= o.v; d -= o.d; return *this; }
    Dual& operator*=(const Dual& o) { *this = *this * o; return *this; }
    Dual& operator/=(const Dual& o) { *this = *this / o; return *this; }

    // Defined below as friends so that mixed Dual/constant expressions work.
    friend Dual operator+(const Dual& a) { return a; }
    friend Dual operator-(const Dual& a) { return Dual(-a.v, -a.d); }
    friend Dual operator+(const Dual& a, const Dual& b) { return Dual(a.v + b.v, a.d + b.d); }
    friend Dual operator-(const Dual& a, const Dual& b) { return Dual(a.v - b.v, a.d - b.d); }
    // Product rule: (ab)' = a'b + ab'
    friend Dual operator*(const Dual& a, const Dual& b) {
        return Dual(a.v * b.v, a.d * b.v + a.v * b.d);
    }
    // Quotient rule: (a/b)' = (a' - (a/b) b') / b
    friend Dual operator/(const Dual& a, const Dual& b) {
        const T q = a.v / b.v;
        return Dual(q, (a.d - q * b.d) / b.v);
    }

    // Comparisons look at the value only (the derivative never decides a branch).
    friend bool operator<(const Dual& a, const Dual& b) { return a.v < b.v; }
    friend bool operator>(const Dual& a, const Dual& b) { return a.v > b.v; }
    friend bool operator<=(const Dual& a, const Dual& b) { return a.v <= b.v; }
    friend bool operator>=(const Dual& a, const Dual& b) { return a.v >= b.v; }
    friend bool operator==(const Dual& a, const Dual& b) { return a.v == b.v; }
    friend bool operator!=(const Dual& a, const Dual& b) { return a.v != b.v; }
};

// Elementary functions: chain rule, f(g)' = f'(g) g'. `using std::...` lets the
// same line work when T is double (std) or another Dual (found by ADL).
namespace detail {
// True only if the whole dual (value and every derivative level) is exactly zero.
inline bool is_zero(double x) { return x == 0.0; }
template <class T> bool is_zero(const Dual<T>& a) { return is_zero(a.v) && is_zero(a.d); }
}  // namespace detail

// sqrt'(0) is infinite, but a CONSTANT zero (nothing seeded, a.d == 0) must keep
// derivative 0, not 0/0 = NaN (which would poison every sum it enters). A seeded
// zero still gives an infinite derivative: the singularity is not hidden.
template <class T> Dual<T> sqrt(const Dual<T>& a) {
    using std::sqrt;
    const T s = sqrt(a.v);
    return Dual<T>(s, detail::is_zero(a.d) ? T(0.0) : a.d / (T(2.0) * s));
}
template <class T> Dual<T> sin(const Dual<T>& a) {
    using std::cos; using std::sin;
    return Dual<T>(sin(a.v), cos(a.v) * a.d);
}
template <class T> Dual<T> cos(const Dual<T>& a) {
    using std::cos; using std::sin;
    return Dual<T>(cos(a.v), -(sin(a.v) * a.d));
}
// |a|: at exactly 0 the derivative is taken from the + branch (a convention; |x|' is
// undefined there). Tested and documented.
template <class T> Dual<T> abs(const Dual<T>& a) {
    return a.v < T(0.0) ? -a : a;
}

// Finiteness checks look at the derivative too: a NaN hidden in `d` must be visible.
// (Eigen's allFinite() / hasNaN() find these by ADL.) Nested duals recurse.
template <class T> bool isfinite(const Dual<T>& a) {
    using std::isfinite;
    return isfinite(a.v) && isfinite(a.d);
}
template <class T> bool isnan(const Dual<T>& a) {
    using std::isnan;
    return isnan(a.v) || isnan(a.d);
}
template <class T> bool isinf(const Dual<T>& a) {
    using std::isinf;
    return isinf(a.v) || isinf(a.d);
}

// Seeding helpers.
//   variable(x):      x as the independent variable, dx/dx = 1. (T must be floating point.)
//   Second derivatives use a nest Dual<Dual<double>>, read as
//     f = .v.v,  df/d(inner) = .v.d,  df/d(outer) = .d.v,  d2f/d(inner)d(outer) = .d.d
//   variable2(x):     x carries BOTH epsilons: use for ONE variable's second derivative f''(x)
//                     (f'' = result.d.d). Do NOT put it on two different inputs: .d.d is then
//                     H_xx + 2 H_xy + H_yy, not H_xy.
//   seed_inner(x), seed_outer(y): one epsilon each, for MIXED partials: seed x with
//                     seed_inner and y with seed_outer, then H_xy = result.d.d.
template <class T> Dual<T> variable(const T& x) { return Dual<T>(x, T(1.0)); }
inline Dual<Dual<double>> variable2(double x) {
    return Dual<Dual<double>>(Dual<double>(x, 1.0), Dual<double>(1.0, 0.0));
}
inline Dual<Dual<double>> seed_inner(double x) {
    return Dual<Dual<double>>(Dual<double>(x, 1.0), Dual<double>(0.0, 0.0));
}
inline Dual<Dual<double>> seed_outer(double x) {
    return Dual<Dual<double>>(Dual<double>(x, 0.0), Dual<double>(1.0, 0.0));
}

}  // namespace halo

// Teach Eigen that Dual<T> is a scalar type, so Mat4<Dual<double>> works
// (Zero, Identity, products, sums) exactly like Mat4<double>.
namespace Eigen {
template <class T>
struct NumTraits<halo::Dual<T>> : NumTraits<T> {
    using Real = halo::Dual<T>;
    using NonInteger = halo::Dual<T>;
    using Nested = halo::Dual<T>;
    using Literal = halo::Dual<T>;

    enum {
        IsComplex = 0,
        IsInteger = 0,
        IsSigned = 1,
        RequireInitialization = 1,
        ReadCost = 2 * NumTraits<T>::ReadCost,
        AddCost = 2 * NumTraits<T>::AddCost,
        MulCost = 3 * NumTraits<T>::MulCost + NumTraits<T>::AddCost
    };

    static Real epsilon() { return Real(NumTraits<T>::epsilon()); }
    static Real dummy_precision() { return Real(NumTraits<T>::dummy_precision()); }
    static Real highest() { return Real(NumTraits<T>::highest()); }
    static Real lowest() { return Real(NumTraits<T>::lowest()); }
};
}  // namespace Eigen
