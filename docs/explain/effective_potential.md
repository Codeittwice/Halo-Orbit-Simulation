# The effective potential E_eff(r, θ)

Code: `include/halo/effective_potential.hpp`. Figures: `python -m viz.potential`, `python -m viz.spacetime`.
PLAN §1.4.

## The idea in one paragraph
A charged particle has a conserved energy E and angular momentum L. Ask: at the point (r, θ), what energy
would a particle with this L need if it sat *still* in r and θ (`π_r = π_θ = 0`)? That energy is
`E_eff(r, θ)`. A particle with energy E can only be where `E ≥ E_eff` (the "allowed region"; its edge is
the zero-velocity curve). Where the landscape `E_eff` is flat (`∂_r E_eff = ∂_θ E_eff = 0`) the particle can
sit forever: that is a **circular orbit**. If the flat point is off the equator (θ ≠ π/2) it is a **halo orbit**.
A flat point that is a local *minimum* is stable (small pushes give small oscillations), a saddle or a maximum is unstable.

## Where the formula comes from
Put `π_r = π_θ = 0` in the mass shell `H = ½ g^{μν} π_μ π_ν = −μ²/2`. Only `t` and `φ` remain, and the shell
is a quadratic equation for `π_t`:

    g^{tt} π_t² + 2 g^{tφ} π_φ π_t + (g^{φφ} π_φ² + μ²) = 0.

Its discriminant (divided by 4) is `D = (g^{tφ} π_φ)² − g^{tt}(g^{φφ} π_φ² + μ²)`. If `D < 0` no real energy
exists there: **forbidden** cell (shaded grey in the map). Two roots; the future-directed one has
`p^t = +√D > 0`, giving (with `E = −p_t`, `p_t = π_t + qA_t`)

    E_eff = −q A_t − (√D − g^{tφ} π_φ) / g^{tt}.

For Kerr–Newman `−q A_t = q Q r / Σ`, the first term of the PLAN. The code is written for *any*
(Spacetime, Field) pair, not just Kerr–Newman. `p_upper_t` recomputes `p^t` independently so a wrong root is caught.

## Derivatives, no hand work
`gradient_E_eff` and `hessian_E_eff` run the same `E_eff` with dual numbers (`Dual<double>` for the gradient,
nested `Dual<Dual<double>>` for the Hessian; see `dual.md`). `is_minimum` applies Sylvester's criterion to the
2×2 Hessian.

## Circular orbits and the ISCO
`equatorial_circular_orbit(sys, r, direction)` finds the L (positive = prograde) at which `∂_r E_eff = 0` on the
equator, by scanning L for a sign change and bisecting. The orbit is radially stable where `∂²_r E_eff > 0`.
`find_isco` scans r inwards from far away and stops where that second derivative changes sign (the
**innermost stable circular orbit**, the inner edge of an accretion disc).

## How it is tested (all against formulas written independently)
| Check | Reference | Result |
|---|---|---|
| E_eff, a=0, Q=0 | `E² = (1−2/r)(1+L²/r²)` | 1e-13 |
| E_eff, a=0, Q≠0, both signs of q | Reissner–Nordström `qQ/r + √(f(1+L²/r²))` | 1e-12 |
| Schwarzschild ISCO | r=6, E=√(8/9), L=√12 | 1e-6 |
| Kerr ISCO, a=0.3, 0.5, 0.9, pro- and retrograde | Bardeen–Press–Teukolsky formula, and E=√(1−2/(3r)) | 1e-6 |
| Kerr circular E, L at r=10, 15 | Bardeen–Press–Teukolsky closed forms | 1e-9 |
| Circular orbit integrated for 100 periods | |Δr|, |Δθ| < 1e-8 | pass |
| Turning points of an integrated orbit | roots of R(r) and Θ(θ) built from E, L, K | 1e-8 |

## Reading the figures
- `potential_kerr.png`, `potential_charged.png`: contours of E_eff in the meridional plane
  `ρ = √(r²+a²) sin θ`, `z = r cos θ` (the plane in which the ring singularity is a point at ρ = a, z = 0).
  The charged one uses the literal parameters of PLAN §8 (a²=0.6, Q²=0.95, q̃=−5, L=1): the deep dark
  basin is the equatorial minimum; M5 decides whether the shallow lobe above it hides a halo.
- `spacetime_bh.png`: A) light cones narrow towards the ergosurface; B) the frame-dragging angular
  velocity ω and the two null angular velocities; C) the embedding funnel of the equatorial slice.
