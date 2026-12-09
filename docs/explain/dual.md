# Dual numbers: exact derivatives without writing them

Code: [include/halo/dual.hpp](../../include/halo/dual.hpp). Tests: [tests/test_dual.cpp](../../tests/test_dual.cpp). PLAN §3.2.

## Why we need them
The halo finder needs ∇E_eff and its Hessian (Newton's method, stability), and the integrators need ∂H/∂x. Writing those by hand for the Kerr–Newman metric is long and a bug magnet; finite differences are inexact. A **dual number** gives the derivative of *any* expression that is written with `+ − × ÷ sin cos sqrt`, exactly, for free. This is why every physics function in this project is templated on `Scalar`: the same code runs with `double` (a value) and `Dual<double>` (a value and a derivative).

## The idea in four lines
A `Dual<double>` is a pair `(v, d)`: a value and "how fast it changes". Seed the variable you differentiate with respect to as `(x, 1)`, everything else as constants `(c, 0)`, and apply the calculus rules at every operation:

| operation | value | derivative |
|---|---|---|
| a + b | a.v + b.v | a.d + b.d |
| a · b | a.v · b.v | a.d · b.v + a.v · b.d (product rule) |
| a / b | q = a.v / b.v | (a.d − q · b.d) / b.v (quotient rule) |
| sin a | sin a.v | cos(a.v) · a.d (chain rule) |
| cos a | cos a.v | −sin(a.v) · a.d |
| √a | s = √a.v | a.d / (2s) |

That is all of `dual.hpp`. The value `v` is computed by exactly the same arithmetic as plain `double`, so it is bit-identical (the tests check this).

## A worked picture
`apps/dual_trace` evaluates Σ = r² + a² cos²θ one operation at a time and prints `(v, d)` at every step. Seeding r (so d means ∂/∂r), at a = 0.8, r = 1.5, θ = 1:

![graph](fig/dual_graph.png)

The seed `d = 1` enters at `r`, the product rule turns it into `2r = 3` at `r*r`, the constants carry `d = 0`, and the sum passes `3` through: ∂Σ/∂r = 3 = 2r. Seeding θ instead (same expression, same code):

![graph theta](fig/dual_graph_theta.png)

Here `d cos θ = −sin 1 = −0.84147` and the chain rule carries it to `∂Σ/∂θ = −2a² cosθ sinθ = −0.58195`.

## Why not finite differences?
A finite difference `(f(x+h) − f(x−h)) / 2h` has two errors: truncation (too large h) and rounding (too small h). It can never reach machine precision:

![fd](fig/dual_vs_fd.png)

(This figure is a teaching demo with a tiny pure-Python copy of the same dual rules; the C++ tests make the same comparison on the real metric.) The best finite-difference error here is about 5e-12. The dual number has no step size and matches the analytic derivative to rounding.

## Second derivatives: nest them
`Dual<Dual<double>>` is a dual whose value and derivative are themselves duals. It carries two independent "epsilons" (call them inner and outer):

| read | meaning |
|---|---|
| `.v.v` | f |
| `.v.d` | df/d(inner) |
| `.d.v` | df/d(outer) |
| `.d.d` | d²f/d(inner)d(outer) |

- **One variable, f''(x):** seed with `variable2(x)` (both epsilons on x). `f'' = result.d.d`.
- **Mixed partial, H_xy:** seed x with `seed_inner(x)` and y with `seed_outer(y)`. `H_xy = result.d.d`.
- The Hessian of E_eff (M4/M5) and the Jacobian of the Hamiltonian flow use exactly this: diagonal entries with `variable2`, off-diagonal entries with the inner/outer pair.

```cpp
using halo::Dual;
Dual<double> x = halo::variable(2.0);          // x = 2, dx = 1
auto y = halo::sin(x * x);                      // y.d = cos(4) * 4

auto X = halo::variable2(2.0);
auto p = X*X*X - 2.0*X*X;                       // p.d.d = 6x - 4 = 8

auto u = halo::seed_inner(1.3), w = halo::seed_outer(0.7);
auto f = u * w * w;                             // f.d.d = d2(x y^2)/dx dy = 2y = 1.4
```

## Things to know (the traps)
Several of these were found by an independent reviewer and now have tests.
- **`variable2` on two different inputs is wrong for mixed terms.** Both inputs then carry the same epsilons and `.d.d` becomes H_xx + 2 H_xy + H_yy. Use `seed_inner` / `seed_outer`.
- **A plain `Dual<double>` cannot be mixed into nested code.** `Dual<Dual<double>>(d)` is explicit on purpose: an implicit lift would treat `d` as a constant at the outer level and silently drop its derivative. Numbers (`2.0`, `3`) convert implicitly, as constants.
- **`Dual<int>` does not compile** (static assertion), because `variable(2)` would otherwise truncate values and derivatives to integers. Write `variable(2.0)`.
- **A constant zero under `sqrt` has derivative 0**, not NaN. A *seeded* zero gives an infinite derivative: the singularity is visible, not hidden.
- **NaN can hide in `d`.** Use `halo::isfinite`, `isnan`, `isinf` (they check value and derivative, recursively). `matrix.allFinite()` works through them.
- **`abs` at exactly 0 takes the `+` branch** (a convention; |x|' is undefined there).
- **Comparisons look at `v` only.** An `if (r < r_min)` never depends on the derivative, which is what we want, but it means a derivative is only the derivative *on that branch*.
- **Only `+ - * / sin cos sqrt abs` exist.** Needing `atan2`, `exp`, `pow`, ... means adding the one-line chain-rule rule next to the others in `dual.hpp` plus a test with a *non-unit* inner derivative (seeding `d = 1` hides a dropped chain factor).
- **Division by an exact zero** still gives NaN in the derivative (and inf in the value). That is a genuine singularity and the value is already infinite.
- **Inside `namespace halo`, an unqualified `sin(double)` fails to compile**, because `halo::sin` hides `std::sin`. Write `using std::sin;` first, as the physics code does. It is a compile error, never a silent wrong answer.
- **Seed one variable at a time.** Eight inputs means eight passes for a full gradient. That is cheap for our sizes.
- **Singular points stay singular.** The stop conditions in `events.hpp` (M3) handle the ring and axis.
- **Eigen compatibility.** `NumTraits<Dual<T>>` at the bottom of the header is what lets `Mat4<Dual<double>>` do products, sums, `trace()`, 2x2 `inverse()` and `determinant()`. Not yet checked: `Mat<Dual> * Mat<double>` (mixed scalar types); convert explicitly if you need it.

## What the tests prove
Exact derivatives of sin, cos, sqrt, products, quotients and a composite, with unit *and* non-unit inner derivatives; every operator; nested second derivatives of a cubic and of x sin x, √x, cos x, 1/x; Σ' and Σ'' against calculus; mixed partials and a mixed Hessian entry of the toy Hamiltonian; ∂g and ∂g⁻¹ of the Kerr–Newman metric against central finite differences (judged with the finite difference's own error model, see the validation log); ∂H/∂t = ∂H/∂φ = 0 exactly (and the other derivatives are checked to be non-zero); ∂H/∂p equals g^{μν}π_ν; Eigen operations. Every test was also shown to fail when `dual.hpp` is deliberately broken (seven mutations, see `docs/validation_log.md`).

Try it yourself: [notebooks/01_dual_numbers.ipynb](../../notebooks/01_dual_numbers.ipynb).
