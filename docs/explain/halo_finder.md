# The halo finder and stability analysis

Code: `include/halo/halo_finder.hpp`, `include/halo/stability.hpp`, `apps/halo.cpp`. PLAN §4.
Figures: `python -m viz.potential --halo-csv ...`, `python -m viz.bifurcation`.

## What it does (one run = one parameter set a, Q, q̃, L)
1. **Grid scan** of `E_eff(r, θ)` (200 × 100, log-spaced in r, θ from `theta_min` to π/2).
2. **Seeds**: grid cells lower than all 8 neighbours (candidate minima) and cells where `|∇E_eff|` is a local
   minimum (catches saddles and maxima, which are not minima of E_eff itself).
3. **Newton** on `∇E_eff = 0` from each seed: step `−H⁻¹ g` with the dual-number Hessian, halving the step until
   `|g|` decreases, and clamped to the search box. Converged when `|g| < 1e-12`. Roots closer than `1e-6` are one root.
4. **Classify** by the Hessian eigenvalues: both positive = minimum (stable), both negative = maximum, mixed = saddle.
   θ₀ within `1e-8` of π/2 is "equatorial", otherwise a **halo orbit** (reported together with its mirror π − θ₀).
5. **Validate** (`analyze`):
   - *Carter check:* at the orbit `R(r₀) = R′(r₀) = Θ(θ₀) = Θ′(θ₀) = 0` with K computed there. `R(r₀) = 0` and
     `Θ(θ₀) = 0` hold by construction (K is built from p_θ = 0 and E from E_eff, which solves the mass shell), so they only
     test the arithmetic (columns kept in the struct, not in `residual_max`). The INDEPENDENT checks are `R′(r₀) = 0`
     and `Θ′(θ₀) = 0` (the force balance): `residual_max` uses only those.
   - *Flow Jacobian:* the 4×4 Jacobian of the Hamiltonian flow on (r, θ, p_r, p_θ) has purely imaginary eigenvalues
     `±iω_r, ±iω_θ` at a stable orbit. These are the radial and vertical epicyclic frequencies. `omega_*` are in the
     affine parameter λ; `omega_*_t = omega_* / p^t` is in coordinate time.
   - *Energy:* `E`, `E2_lt_1` (is `E² < 1`? the criterion of Li et al. that this project tests; NOT meaningful for E < 0,
     where a strongly bound orbit has large E²) and `E_lt_mu` (`E < μ`: the particle cannot escape to infinity).

## Two stability checks, and what "stable" means here
A positive-definite Hessian of E_eff says the orbit is a local minimum of the effective potential. The flow Jacobian
says the *linearised* reduced dynamics on (r, θ, p_r, p_θ) at fixed E, L has purely imaginary eigenvalues. At a
stationary point these are two forms of the same statement (`H_qq = p^t Hess(E_eff)`, so `ω² = eig(H_pp H_qq)`: a
test uses this as an independent route to the frequencies), so their agreement tests the implementation, not new
physics. "Stable" means **linearly stable in the reduced flow**, not nonlinear stability; M6 checks the dynamics by
integrating a perturbed orbit.
For mixed modes (off the equator r and θ oscillations couple) which frequency is called `omega_r` and which
`omega_theta` is a label by dominant eigenvector weight; the SET of two frequencies is exact. An unstable orbit with
one real (growing) pair has only one oscillating pair, so the other frequency is NaN.

## Validation (see `docs/validation_log.md`)
- Kerr circular orbits: epicyclic frequencies match the closed forms
  `ω_r² = Ω²(1 − 6/r + 8a r^{−3/2} − 3a²/r²)`, `ω_θ² = Ω²(1 − 4a r^{−3/2} + 3a²/r²)` to 1e−8
  (this validates the whole Jacobian chain, including the nested duals).
- A *constructed* off-equator orbit (solve `∇E_eff = 0` for (q̃, L) at a chosen (r, θ)) is rediscovered by the finder
  and passes the Carter residuals at ~1e−16.

## Result for the PLAN §8 question (a² = 0.6, Q² = 0.95, q̃ = −5; internal convention)
A **pitchfork bifurcation** in L (`data/m5/fig/bifurcation.png`). For `L < L_crit` (between 0.94 and 0.95) the
equatorial minimum has become a saddle and two mirror **stable halo minima** exist; as `L → L_crit` they merge back
onto the equator (θ₀ → 90°, ω_θ → 0). At L = 1 (the literal value) only the equatorial minimum exists, which is why a
quick prototype found "no halo": L = 1 is just beyond the bifurcation. Whether Kovář's Fig. 4b (L̃ = 1) corresponds to
a halo therefore depends on conventions (scaling of L̃, q̃, e²): the open 🔒 gate in `docs/conventions.md`.
