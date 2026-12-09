# Extending the simulator

Rule (PLAN §2b): adding one of these means **one new file plus one registry line**, without editing the core. If a core edit is needed, that is a design failure to report.

Status: stub written at M0, kept current at every milestone. The worked example will be dyonic KN (M6c).

## Add a spacetime
1. New header `include/halo/spacetimes/<name>.hpp` with a class satisfying `Spacetime` (`concepts.hpp`): `template<class S> Mat4<S> g(const std::array<S,4>& x)`, `g_inv(x)`, `name()`, `static from_json(json)`, `static example_configs()` (parameter sets for the generic tests). Worked example: `spacetimes/kerr_newman.hpp`.
2. Physics functions are templated on `Scalar` (so dual numbers work). No hand-coded derivatives.
3. Optional: `static constexpr bool has_carter = true;` plus `K()`, `R()`, `Theta()` if separable. Declare stationarity and axisymmetry or the halo finder refuses to run.
4. Registry: include the header in `registry.hpp`, append the type to `SpacetimeVariant`, add one line to `spacetime_registry()`.
5. Tests: nothing to write for the generic checks (they run over every registered model: g·g⁻¹=I, symmetries, derivatives vs finite differences, conservation). Add only the model's own physics limits.

## Add a field
Same pattern with `include/halo/fields/<name>.hpp`, concept `Field` (`template<class S> Vec4<S> A(const std::array<S,4>& x)`, `example_configs()`), registry line in `field_registry()`. A field reads shared numbers (e.g. a, Q) from the spacetime block via `inherit_params`, so the config states them once. Worked example: `fields/kn_charge.hpp`. Declare `static constexpr bool has_equatorial_symmetry = true;` if the model has theta -> pi - theta symmetry (the generic tests then check it).

## Add an integrator
`include/halo/integrators/<name>.hpp` satisfying `Integrator` (defined at M3). Registry line. No orbit-code or app edits.

## Add a per-orbit quantity
One function in `observables/` plus registering its column name. Finder and writers stay untouched.

## Add a sweep variable
A dotted-path name in the config `sweep` block (e.g. `spacetime.a`, `particle.qt`) with a range and a scaling (`lin`, `log`, `symlog`). Nothing else.

## Add a figure
A new `python/plot_*.py` reading an existing CSV by column name.
