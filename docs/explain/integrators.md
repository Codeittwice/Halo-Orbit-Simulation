# Integrators: RK4, DOPRI5 and Gauss–Legendre

Code: `include/halo/integrators/{rk4,dopri5,gauss_legendre}.hpp`, driver `include/halo/orbit.hpp`.
Figure: `python -m viz.integrators ...` (see the docstring), output `data/m3/fig/integrators.png`.

## What is being integrated

State `y = (t, r, θ, φ, p_t, p_r, p_θ, p_φ)`. The equations of motion are Hamilton's equations
for `H = ½ g^{μν} π_μ π_ν`, `π = p − qA` (`hamiltonian.hpp`, PLAN §1.3):

    dx^μ/dλ =  ∂H/∂p_μ = g^{μν} π_ν
    dp_μ/dλ = −∂H/∂x^μ          (computed with dual numbers, nothing coded by hand)

`λ` is the affine parameter (proper time divided by the mass). Every integrator solves
`dy/dλ = f(y)` with the same `f = hamilton_flow`; they differ only in how a step is taken.

## The three methods

**RK4** (fixed step, order 4). Four evaluations of `f` per step, combined as
`y + h/6 (k1 + 2k2 + 2k3 + k4)`. Easy to read, accurate for its cost, but **not symplectic**:
the energy error does not oscillate, it creeps in one direction (*secular drift*).

**DOPRI5** (adaptive, order 5 with an embedded order 4). Seven evaluations per step (the last is
reused as the first of the next). The difference between the 5th and 4th order answers estimates the
local error. A step is accepted if the scaled error is ≤ 1, and the next `h` is
`0.9 · err^(−1/5) · h` (limited to a factor 0.2…5). So the step shrinks near periapsis, where the
orbit bends fast, and grows at apoapsis (middle panel of the figure). Use it for exploring orbits and
whenever accuracy matters more than a structure-preserving property. Tolerances `rtol`, `atol` come
from the config.

**Gauss–Legendre** (fixed step, order 4, implicit, 2 stages). It is **symplectic**: it exactly
preserves the geometric structure of Hamiltonian flow, so `H` oscillates around its true value with a
bounded amplitude instead of drifting. That is what you want for runs of thousands of orbital periods
(M6). The price is that each step solves a small nonlinear system; here by fixed-point iteration,
which needs no Jacobian and converges for the step sizes used. If it does not converge, the step
returns `ok = false` and the driver stops with `solver_failed` rather than continuing with garbage.

## What the figure shows

Same orbit (`a=0.5, Q=0.3`, neutral, `r=10`, 10⁴ M of affine time):

| method | step | max \|ΔH\| | trend in \|ΔH\| |
|---|---|---|---|
| RK4 | 2 | 5.7e−8 | grows steadily |
| Gauss–Legendre | 2 | 3.2e−9 | flat (ratio last/first fifth = 1.00) |
| DOPRI5 | adaptive, rtol 1e−12 | 2.3e−13 | slow, tiny growth |

## Why not just always use DOPRI5?

DOPRI5 at tight tolerance is the most accurate here, but its error still grows with time, linearly
at best. A symplectic method's error stays bounded forever, which is the right property to confirm
that a halo orbit stays on its torus for ≥1000 periods.

## Stop conditions

`events.hpp`: ring (`Σ < ε`), axis (`sin θ < ε`), escape (`r > r_escape`), negative `r`
(disallowed until M9), non-finite state, plus the driver's `max_lambda`, `max_steps`,
`step_too_small`, `solver_failed`. The orbit is **stopped and the reason is written to the sidecar**,
never pushed through: near the ring the step collapses and near the axis `1/sin²θ` blows up.

A charged orbit that falls toward the horizon ends with `step_too_small`: Boyer–Lindquist
coordinates are singular at `Δ = 0`, `p_r` grows without bound there, and the step collapses. That is
a coordinate artefact, not a physics error, and is flagged rather than hidden.

## Adding your own integrator

One new header with `step`, `name`, `from_json` and `static constexpr bool adaptive`
(the `Integrator` concept in `concepts.hpp`), one line in `registry.hpp`. Select it in the config with
`"integrator": {"type": "<name>"}`.
