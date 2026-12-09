---
title: "Claude Code brief: Kerr–Newman halo-orbit simulator (C++)"
tags: [BEP, kerr-newman, halo-orbits, simulator, cpp, claude-code]
date: 2026-12-09
status: brief — hand to Claude Code; Hristo verifies at the gates marked 🔒
---

# Claude Code brief: Kerr–Newman halo-orbit simulator

## 0. Context (read first)

This is the numerical core of Hristo's BEP (TU/e Applied Physics). The physics goal:

> Map where **stable off-equatorial circular orbits ("halo orbits") of charged test particles** exist around **Kerr–Newman (KN) naked singularities** ($a^2 + Q^2 > M^2$), record their **energies**, and test whether this reconciles Kovář, Stuchlík & Karas (2008, arXiv:0803.3155; halo orbits exist) with Li, Del Grosso & Kaplan (2026, arXiv:2511.18821; off-equatorial orbits forbidden for electric charge, assuming $E^2<1$, checked only at $a=Q=0.5$).

The program must:

1. Evaluate the KN metric, inverse metric and electromagnetic potential.
2. Integrate charged test-particle orbits, using Hamiltonian form and checking conservation laws.
3. Compute the 2D effective potential $E_\text{eff}(r,\theta)$ and find and classify its stationary points.
4. Confirm stability dynamically.
5. Scan the parameter space $(a, Q, \tilde q, L)$ and write tables, which later feed plotting and ML.

**Language: C++20 for everything computational.** Python is used only for plotting and later ML. Hristo wants to read, understand and partly write the code himself, so **readability beats cleverness** (see §2).

---

## 1. Physics specification

### 1.1 Units and conventions

- Geometrised Gaussian units: $G = c = 1$, $M = 1$. All lengths are in units of $M$.
- Test particle with rest mass $\mu$ (set $\mu = 1$) and charge $q$. Use the specific charge $\tilde q = q/\mu$.
- Metric signature $(-,+,+,+)$. Boyer–Lindquist coordinates $(t, r, \theta, \phi)$.
- 🔒 **Convention gate:** before M5, Hristo checks Kovář et al. Sec. 2 for their charge scaling ($e$ vs $Q$, $\tilde q$), the sign of $qQ$, and whether they quote $a$ or $a^2$. The results go in `docs/conventions.md`. **Every parameter conversion goes through one function** (`units.hpp`), never inline.

### 1.2 Kerr–Newman spacetime

$$\Sigma = r^2 + a^2\cos^2\theta,\qquad \Delta = r^2 - 2Mr + a^2 + Q^2$$

**Covariant metric** (needed for tests and $p^\mu$):

$$g_{tt} = -\left(1 - \frac{2Mr - Q^2}{\Sigma}\right),\quad g_{t\phi} = -\frac{a\sin^2\theta\,(2Mr - Q^2)}{\Sigma},\quad g_{\phi\phi} = \frac{\left[(r^2+a^2)^2 - \Delta a^2\sin^2\theta\right]\sin^2\theta}{\Sigma},\quad g_{rr} = \frac{\Sigma}{\Delta},\quad g_{\theta\theta} = \Sigma$$

**Inverse metric:**

$$g^{tt} = -\frac{(r^2+a^2)^2 - \Delta a^2\sin^2\theta}{\Sigma\Delta},\quad g^{t\phi} = -\frac{a(2Mr - Q^2)}{\Sigma\Delta},\quad g^{\phi\phi} = \frac{\Delta - a^2\sin^2\theta}{\Sigma\Delta\sin^2\theta},\quad g^{rr} = \frac{\Delta}{\Sigma},\quad g^{\theta\theta} = \frac{1}{\Sigma}$$

**Four-potential:**

$$A_\mu\,dx^\mu = -\frac{Qr}{\Sigma}\left(dt - a\sin^2\theta\,d\phi\right)\quad\Rightarrow\quad A_t = -\frac{Qr}{\Sigma},\quad A_\phi = \frac{Qra\sin^2\theta}{\Sigma}$$

For a naked singularity $\Delta > 0$ everywhere, so there are no horizons. The remaining singular sets are the ring $\Sigma = 0$ ($r = 0$, $\theta = \pi/2$) and the coordinate axis $\sin\theta = 0$.

### 1.3 Hamiltonian

$$H(x, p) = \tfrac12 g^{\mu\nu}(x)\,\pi_\mu\pi_\nu,\qquad \pi_\mu = p_\mu - qA_\mu,\qquad H = -\tfrac12\mu^2 \text{ on shell}$$

The equations of motion in affine parameter $\lambda$ (proper time $/\mu$) are $\dot x^\mu = \partial H/\partial p_\mu$ and $\dot p_\mu = -\partial H/\partial x^\mu$.

The conserved quantities are $E = -p_t$, $L = p_\phi$, $H$, and the Carter constant

$$K = \pi_\theta^2 + \left(aE\sin\theta - \frac{L}{\sin\theta}\right)^2 + \mu^2 a^2\cos^2\theta .$$

These separate the motion into $\Sigma\,\dot r = \pm\sqrt{R(r)}$ and $\Sigma\,\dot\theta = \pm\sqrt{\Theta(\theta)}$, where

$$R(r) = \left[(r^2+a^2)E - aL - qQr\right]^2 - \Delta\left(\mu^2 r^2 + K\right),\qquad \Theta(\theta) = K - \mu^2a^2\cos^2\theta - \left(aE\sin\theta - \frac{L}{\sin\theta}\right)^2 .$$

🔒 Hristo derives $R$ and $\Theta$ independently. Claude Code implements them as written and uses them **only as checks**, never inside the integrator.

### 1.4 Effective potential (the halo-orbit object)

At fixed $L$, $\tilde q$, set $\pi_r = \pi_\theta = 0$ and solve the mass shell for $E$. With $\pi_\phi = L - qA_\phi$:

$$D = (g^{t\phi}\pi_\phi)^2 - g^{tt}\left(g^{\phi\phi}\pi_\phi^2 + \mu^2\right),\qquad E_\text{eff}(r,\theta) = \frac{qQr}{\Sigma} - \frac{\sqrt{D} - g^{t\phi}\pi_\phi}{g^{tt}} .$$

This is the **future-directed root** ($p^t = +\sqrt{D} > 0$). Assert that $p^t > 0$ in debug builds.

- **Circular orbit at $(r_0, \theta_0)$** means $\partial_r E_\text{eff} = \partial_\theta E_\text{eff} = 0$.
- **Halo orbit** means such a point with $\theta_0 \ne \pi/2$.
- **Stable** means the Hessian of $E_\text{eff}$ in $(r,\theta)$ is positive definite (a local minimum).
- **Independent check:** at a found orbit, $R(r_0) = R'(r_0) = \Theta(\theta_0) = \Theta'(\theta_0) = 0$ to tolerance, using the $K$ computed there.
- **Second stability check:** the eigenvalues of the Jacobian of the Hamiltonian flow on the reduced phase space $(r, \theta, p_r, p_\theta)$ at the fixed point are purely imaginary. Their magnitudes are the radial and vertical epicyclic frequencies, which are reported.

The spacetime is symmetric under $\theta \to \pi - \theta$, so search $\theta \in (0, \pi/2)$ and report halo orbits as mirror pairs.

---

## 2. Code rules (copy §2 and §2b into `CLAUDE.md`)

- **C++20, CMake ≥ 3.20, header-mostly.** Dependencies come in via `FetchContent` only:
  - Eigen 3.4 (small matrices and eigenvalues)
  - Catch2 v3 (tests)
  - nlohmann/json (configs)
  - optionally OpenMP (scans)
- Must build on **Windows** (MSVC or MinGW, Ninja) and on Linux/WSL. No POSIX-only calls.
- **Readability first.** Hristo is learning from this code.
  - One concept per header.
  - Every physics function gets a comment citing the equation number in this file (e.g. `// PLAN §1.4`).
  - Use variable names that match the maths (`Sigma`, `Delta`, `pi_phi`).
  - No template metaprogramming beyond the `Scalar` template, the §2b concepts and the registry `std::variant`.
- **Every function that evaluates physics is templated on `Scalar`**, so the same code runs with `double` and with dual numbers (§3.2). This is how derivatives are obtained: **no hand-coded derivatives anywhere.**
- Write the tests before or together with each module. A milestone is done only when its acceptance tests pass.
- Prefer clear over fast until M8. Optimise only with a profiler and only if a scan is too slow.
- After each milestone, append to `docs/validation_log.md`: what was tested, the numbers obtained, and the tolerances used.
- **Learning tasks** are marked 🎓. By default Claude Code implements them, plus a short `docs/explain/<topic>.md` covering what the code does and why. If Hristo says *"leave X for me"*, create only the header with signatures, a `// TODO(Hristo)` body and the failing tests, then continue with the parts that don't depend on it.
- Never silently change a convention. Ask first.

---

## 2b. Extensibility (design requirement, not an afterthought)

Hristo wants to add things later: other spacetimes, other fields, new integrators, new observables, new plots. **Adding one of these must mean writing one new file plus one registry line, without editing the core.** Claude Code checks every design decision against this rule.

### Plug-in points

| You want to add… | You write | You do **not** touch |
|---|---|---|
| A new metric (Kerr–Taub–NUT, a deformed Kerr, a wormhole, …) | `spacetimes/<name>.hpp` satisfying the `Spacetime` concept | Hamiltonian, integrators, finder, scan |
| A new EM field (Wald uniform field, dipole, magnetic charge, …) | `fields/<name>.hpp` satisfying the `Field` concept | same |
| A new integrator | `integrators/<name>.hpp` satisfying `Integrator` | orbit code, apps |
| A new per-orbit quantity (e.g. redshift, orbital period) | one function in `observables/` + register its column name | finder, writers |
| A new sweep variable | a name in the config `sweep` block | scan code |
| A new figure | a new `python/plot_*.py` reading existing CSV | anything in C++ |

### C++ mechanics (kept simple)

- **Compile-time interfaces with C++20 `concept`s, not virtual classes.** The physics must be templated on `Scalar` for dual numbers, and virtual functions can't be templates. Example:
  ```cpp
  template<class S>
  concept Spacetime = requires(const S& s, std::array<double,4> x) {
      { s.template g_inv<double>(x) } -> std::same_as<Mat4<double>>;
      { s.template g<double>(x) }     -> std::same_as<Mat4<double>>;
      { s.name() } -> std::convertible_to<std::string_view>;
      { S::from_json(nlohmann::json{}) } -> std::same_as<S>;
  };
  ```
  `Field` is the same pattern with `A<Scalar>(x)` returning a covector.
- **Metric and field are separate objects.** Every physics routine takes a `(Spacetime, Field)` pair, so any metric can combine with any field (Kerr + Wald, Schwarzschild + dipole, …). The plain KN case is `KerrNewman` + `KNCharge`.
- **Runtime selection via `registry.hpp`.** This holds a `std::variant` of all registered models and a `std::map<std::string, factory>`. The config names the model (`"spacetime": {"type": "kerr_newman", …}`), and the apps call `std::visit` once at the top and run fully templated code underneath. **The registry is the only file that lists the models.**
- **Optional capabilities via traits.** Only separable spacetimes have a Carter constant. A model opts in with `static constexpr bool has_carter = true;` plus `K()`, `R()`, `Theta()`. Generic code checks `if constexpr (has_carter<S>)` and otherwise falls back to the purely numerical checks (conservation of H, E, L; force balance). The halo finder and the integrators need only stationarity and axisymmetry ($\partial_t$, $\partial_\phi$ symmetries); a model declares those or the finder refuses to run.
- **Generic test suite.** `tests/test_spacetime_generic.cpp` is a Catch2 `TEMPLATE_LIST_TEST_CASE` over every registered spacetime and field. It checks: $g\,g^{-1} = I$, symmetry under $\theta \to \pi-\theta$ (if declared), dual-number derivatives against finite differences, and conservation along a sample orbit. **A new model gets all of these tests for free.** It adds only its own physics limits.
- **Self-describing output.** Every CSV gets a JSON sidecar with the model names and parameters, the full config, the git commit hash, `schema_version` and the column list. Python scripts read columns by name, never by position, so adding a column never breaks an old plot.
- **Config-driven sweeps.** The sweep block lists any parameter by its dotted path (`"spacetime.a"`, `"field.P"`, `"particle.qt"`) with a range and a scaling (`lin`, `log`, `symlog`). A new parameter in a new model is sweepable immediately.
- **No magic numbers in the core.** Tolerances, grid sizes and epsilons live in config with documented defaults.

### `docs/extending.md`

Claude Code writes this at M0 and keeps it current. It's a short checklist per plug-in point (which file, which functions, which registry line, which tests to add), with the dyonic-KN extension (M6c) as the worked example.

---

## 3. Architecture

### 3.1 Repository layout

```
halo-kn/
├── CLAUDE.md                  # §2 rules + pointer to this PLAN
├── PLAN.md                    # this file
├── CMakeLists.txt
├── include/halo/
│   ├── units.hpp              # parameter structs, convention conversions (§1.1)
│   ├── dual.hpp               # forward-mode dual numbers 🎓
│   ├── concepts.hpp           # Spacetime / Field / Integrator concepts (§2b)
│   ├── registry.hpp           # name → model lookup, the only list of models (§2b)
│   ├── spacetimes/            # one header per metric
│   │   ├── kerr_newman.hpp    # Sigma, Delta, g_mu_nu, g^mu_nu (§1.2)
│   │   └── dyonic_kn.hpp      # extension demo: magnetic charge P (M6c)
│   ├── fields/                # one header per EM field
│   │   ├── kn_charge.hpp      # A_mu of §1.2
│   │   └── kn_dyonic.hpp      # adds magnetic charge P
│   ├── hamiltonian.hpp        # generic H for any (Spacetime, Field) (§1.3)
│   ├── invariants.hpp         # E, L always; K, R, Theta only if separable (§1.3)
│   ├── state.hpp              # State = {x[4], p[4]}, helpers
│   ├── integrators/
│   │   ├── rk4.hpp            # fixed-step RK4 🎓
│   │   ├── dopri5.hpp         # adaptive Dormand–Prince 5(4)
│   │   └── gauss_legendre.hpp # implicit symplectic (2-stage, order 4)
│   ├── events.hpp             # stop conditions (ring, axis, escape, max steps)
│   ├── effective_potential.hpp# E_eff(r,theta) (§1.4) 🎓
│   ├── halo_finder.hpp        # grid seed → Newton → classify (§4)
│   ├── force_balance.hpp      # pointwise circular-orbit balance (§4b)
│   ├── stability.hpp          # Hessian, flow Jacobian, epicyclic freqs
│   ├── scan.hpp               # parameter-grid driver
│   └── io.hpp                 # CSV writers, JSON config reader
├── apps/
│   ├── orbit.cpp              # integrate one orbit from a JSON config
│   ├── potential_map.cpp      # dump E_eff on an (r,theta) grid
│   ├── halo.cpp               # find halo orbits for one parameter set
│   ├── balance_map.cpp        # §4b maps (modes A and B)
│   ├── inspect.cpp            # dump every object at a point for viz (§4c-bis)
│   └── scan.cpp               # run a parameter scan
├── tests/                     # Catch2, one file per module
├── configs/                   # JSON inputs (kovar_fig4b.json, li_control.json, …)
├── python/                    # plotting only (matplotlib, numpy, pandas, plotly) — see §4c
│   ├── plot_orbit.py          # 3D orbit (static + interactive), meridional view, drift
│   ├── plot_potential.py      # E_eff contour map with extrema (Kovář Figs. 4–6)
│   ├── plot_balance_map.py    # existence/stability maps + Θ(θ,ω) heatmaps (Kovář Fig. 7, Li Fig. 10)
│   ├── plot_families.py       # θ0(r0) halo families (Li Figs. 2, 5)
│   └── plot_regions.py        # scan region maps
├── python/viz/                # visualization package, one module per §4c-bis topic + gallery.py
├── notebooks/                 # 🎓 one Jupyter notebook per learning topic
├── docs/
│   ├── conventions.md         # 🔒 filled with Hristo at M5
│   ├── extending.md           # checklist: how to add a spacetime/field/integrator/output (§2b)
│   ├── validation_log.md
│   └── explain/               # 🎓 short explainers
└── data/                      # outputs, git-ignored
```

### 3.2 Automatic differentiation (`dual.hpp`) 🎓

- `template<class T> struct Dual { T v; T d; };` with `+ - * /`, `sqrt`, `sin`, `cos`, and comparisons on `.v`.
- First derivatives: evaluate with `Dual<double>`, seeding one input at a time. There are only 8 inputs, so forward mode is fine.
- Second derivatives (Hessian of $E_\text{eff}$, Jacobian of the flow): nest as `Dual<Dual<double>>`.
- **Test against central finite differences** (agreement to $10^{-7}$ relative) for $g^{\mu\nu}$, $H$ and $E_\text{eff}$ at random points.
- Optional cross-check: `python/sympy_check.py` computes the same derivatives symbolically at 3 fixed points and compares.

### 3.3 State and integration

- The full state is 8D, $(t, r, \theta, \phi, p_t, p_r, p_\theta, p_\phi)$. Keeping $p_t$ and $p_\phi$ as variables makes their conservation a free sanity test.
- **Integrators:**
  - `rk4`: for teaching and quick looks.
  - `dopri5`: adaptive, the main workhorse for general orbits. Use rtol/atol from config.
  - `gauss_legendre`: implicit, symplectic, fixed step, solved by fixed-point or Newton iteration. Used for long-time stability runs because $H$ has no secular drift.
- **Events and stop conditions:**
  - $\Sigma < \epsilon_\text{ring}$ (stop at the ring)
  - $\sin\theta < \epsilon_\text{axis}$ (stop near the axis; the coordinates break down there)
  - $r > r_\text{max}$ (escape)
  - step count exceeds the limit
  - $r < 0$ crossings are **disallowed until M9**: stop and flag.
- Every orbit output logs $\lambda, t, r, \theta, \phi$, the momenta, and the relative drift of $H$, $E$, $L$, $K$.

---

## 4. Halo-finder algorithm (`halo_finder.hpp`)

Input: $(a, Q, \tilde q, L)$ plus search box $r \in [r_\text{min}, r_\text{max}]$, $\theta \in [\theta_\text{min}, \pi/2]$.

1. **Grid scan.** Evaluate $E_\text{eff}$ on an $N_r \times N_\theta$ grid (default 200 × 100, log-spaced in $r$). Mark cells where $D < 0$ or $p^t \le 0$ as forbidden.
2. **Seeds.** Take grid points that are lower than all 8 neighbours. Also take grid points where $|\nabla E_\text{eff}|$ has a local minimum, so saddles and maxima are caught for completeness.
3. **Refine.** Run Newton on $\nabla E_\text{eff} = 0$ using the dual-number Hessian, with damping and a box constraint. Converge to $|\nabla E| < 10^{-12}$. Deduplicate roots that fall closer than $10^{-6}$.
4. **Classify** using the Hessian eigenvalues: min, max or saddle. Tag each point as equatorial ($|\theta_0 - \pi/2| < 10^{-8}$) or halo.
5. **Validate each stable halo:**
   - $R, R', \Theta, \Theta'$ residuals.
   - Flow-Jacobian eigenvalues purely imaginary, $|\text{Re}| < 10^{-8}$.
   - Epicyclic frequencies $\omega_r$, $\omega_\theta$.
6. **Output row:**
   `a, Q, qt, L, r0, theta0, E, E2_lt_1, K, type, hess_eig1, hess_eig2, omega_r, omega_theta, residual_max`
   Here `E2_lt_1` records whether $E^2 < 1$; testing this assumption from Li et al. is a key column.
7. **Dynamic confirmation** (`apps/halo --confirm`): start at $(r_0, \theta_0)$ with $p_r, p_\theta$ perturbed by $\delta \sim 10^{-6}$, then project back onto the mass shell by re-solving for $p_t$. Integrate for ≥ 1000 orbital periods with Gauss–Legendre. Stable means $\max|r - r_0|$ and $\max|\theta - \theta_0|$ stay bounded at $O(\delta)$. Also compare the oscillation frequencies (from an FFT of $r(\lambda)$, $\theta(\lambda)$) with $\omega_r$, $\omega_\theta$ from step 5.

---

## 4b. Second method: pointwise force balance (`force_balance.hpp`)

Both papers also map **where a circular orbit can sit**, rather than fixing $L$ first. This is an independent cross-check of §4.

For a circular orbit at $(r_0, \theta_0)$ with angular velocity $\omega = d\phi/dt$:

- The 4-velocity is $u^\mu = u^t(1, 0, 0, \omega)$, with $u^t$ from normalisation. It's timelike only if $g_{tt} + 2\omega g_{t\phi} + \omega^2 g_{\phi\phi} < 0$; otherwise the point is forbidden.
- The radial and polar force balance requires, for $i \in \{r, \theta\}$:
  $$\mathcal{A}_i(r,\theta,\omega,\tilde q) \equiv \tfrac12 (u^t)^2\,\partial_i\!\left(g_{tt} + 2\omega g_{t\phi} + \omega^2 g_{\phi\phi}\right) + \tilde q\, F_{i\nu}u^\nu = 0 .$$
  🔒 Hristo checks the sign of the Lorentz term. The test below catches an error either way.
- Use $\partial_i g$ and $F_{i\nu} = \partial_i A_\nu - \partial_\nu A_i$ from dual numbers.
- **Mode A**, Kovář Fig. 7 style: fix $(a, \theta_0)$ and scan $(r_0, Q)$. At each point solve $\mathcal{A}_r = \mathcal{A}_\theta = 0$ for the two unknowns $(\omega, \tilde q)$. Mark the point as "exists" if a real timelike solution is found and "stable" if the $E_\text{eff}$ Hessian there (with $L$, $E$ computed from $u$) is positive definite.
- **Mode B**, Li et al. Fig. 10 style: fix $(a, Q, \tilde q, r_0)$ and evaluate $\mathcal{A}_\theta(\theta, \omega)$ on a grid. Output it for a heatmap, masking non-timelike cells. Zero contours with $\theta \ne \pi/2$ are candidate halo orbits.
- **Cross-check test:** every halo orbit found in §4 must satisfy $\mathcal{A}_r = \mathcal{A}_\theta = 0$ with its own $\omega$ and $\tilde q$ to $10^{-9}$, and the reverse must also hold.

---

## 4c. Figures the code must produce

All plotting is Python (matplotlib). The C++ apps write CSV; each plot script reads one CSV and writes PDF and PNG to `data/<run>/fig/`. Figures go into the thesis as-is, so they need LaTeX-style labels (`text.usetex` optional), consistent colormaps (`viridis` sequential, `RdBu_r` diverging) and units in $M$.

| Script | Figure | Like |
|---|---|---|
| `plot_orbit.py` | **3D orbit.** Cartesian $x = \sqrt{r^2+a^2}\sin\theta\cos\phi$, $y = \sqrt{r^2+a^2}\sin\theta\sin\phi$, $z = r\cos\theta$. Draw the ring singularity (radius $a$ in the equatorial plane) and an equal-aspect box. Static matplotlib plus an optional **interactive Plotly HTML** you can rotate. Side panels: $r(\lambda)$, $\theta(\lambda)$, and the conservation drift of $H, E, L, K$ (log scale) | — |
| `plot_orbit.py --meridional` | The orbit projected onto the meridional plane $(\rho, z)$ with $\rho = \sqrt{r^2+a^2}\sin\theta$, overlaid on the $E_\text{eff}$ contours and the allowed region $E \ge E_\text{eff}$ (zero-velocity curve) | Kovář II-style "halo lobes" |
| `plot_potential.py` | **$E_\text{eff}$ contour map** in the meridional plane $(\rho, z)$, with a switch for raw $(r, \theta)$. Mark minima (●), saddles (×) and maxima (▲) from the halo finder. Shade forbidden regions ($D<0$, horizons if BH) grey. Draw the ring and the axis | **Kovář Figs. 4–6** |
| `plot_balance_map.py` | **Existence/stability map** in the $(r_0, Q)$ plane at fixed $\theta_0$, $a^2$: white where exists, light grey where exists but unstable, dark grey where none. Draw horizons as thick curves when present | **Kovář Fig. 7** |
| `plot_balance_map.py --heatmap` | $\mathcal{A}_\theta(\theta, \omega)$ heatmap at fixed $r_0$, diverging colormap centred on 0, with non-timelike cells masked white, zero contour drawn. Three panels for three radii | **Li et al. Fig. 10** |
| `plot_families.py` | **Halo-orbit families** $\theta_0(r_0)$ obtained by sweeping $L$ at fixed $(a, Q, \tilde q)$. Solid line = stable, dashed = unstable, θ-axis inverted (pole on top), one curve per $Q$ or per $a$. Optional colour by $E$ | **Li et al. Figs. 2, 5** |
| `plot_regions.py` | Scan region maps (M8): halo exists, $\min E$, fraction with $E^2 \ge 1$, in the $(a, Q)$ plane per $\tilde q$ slice. This is the new result of the BEP | — |

Every figure script takes `--config` and is reproducible from the CSV alone; no recomputation happens in Python.

---

## 4c-bis. Visualization layer: "see every object we compute"

Hristo is a visual learner. Being able to **see** any intermediate object is a first-class capability, not a nicety: every matrix, vector field, potential, iteration and spacetime structure in this project.

### Mechanics

- **C++ side, `apps/inspect`:** given a config and a point $(r, \theta)$ (plus $\omega$ or momenta where relevant), dump one JSON with **every object at that point**: $g_{\mu\nu}$, $g^{\mu\nu}$, their product, $\partial_r g$, $\partial_\theta g$, $A_\mu$, $F_{\mu\nu}$, $\pi_\mu$, $u^\mu$, $\nabla E_\text{eff}$, the Hessian with eigenvalues/eigenvectors, the flow Jacobian with eigenvalues, the force-balance terms $\mathcal{A}_i$ split into gravity and Lorentz parts, and $\Sigma$, $\Delta$.
- **Trace mode:** the Newton solver, integrators and sweep refinement accept `--trace`, which records every iterate or step to JSON. This makes the algorithms themselves visible, not just their results.
- **Python side, `python/viz/`:** a small package, one module per topic below. Each figure comes out both as a static PDF/PNG (thesis-ready) and as an **interactive Plotly HTML** with sliders for $(r, \theta, a, Q, \tilde q, L)$ where it makes sense.
- **`python/viz/gallery.py`** builds `data/<run>/gallery/index.html` linking every figure of a run, so one page shows everything.
- **`notebooks/`:** one Jupyter notebook per 🎓 learning topic, mixing explanation, LaTeX and live plots (e.g. `01_dual_numbers.ipynb`, `02_metric.ipynb`, `03_effective_potential.ipynb`, `04_integrators.ipynb`, `05_halo_orbits.ipynb`, `06_spacetime_diagrams.ipynb`).
- **Every `docs/explain/*.md` includes at least one figure.**
- **Extensibility:** viz functions take a model name and work for any registered spacetime or field (§2b).

### Catalogue

**A. Matrices and linear algebra**
- 4×4 heatmaps of $g_{\mu\nu}$, $g^{\mu\nu}$ and $g_{\mu\alpha}g^{\alpha\nu}$ with numbers in the cells, using a diverging colormap centred on 0. A slider moves the point $(r,\theta)$ so you watch components change; the off-diagonal $t\phi$ block lights up from frame dragging.
- $\partial_r g_{\mu\nu}$, $\partial_\theta g_{\mu\nu}$ and $F_{\mu\nu}$ (antisymmetric) as heatmaps.
- The Hessian of $E_\text{eff}$ (2×2) shown both as a matrix and as its **eigen-ellipse with eigenvector arrows** drawn on the potential map at the extremum. A minimum has both arrows pointing "up".
- The flow Jacobian (4×4) as a heatmap plus its **eigenvalues in the complex plane**. Stable means all on the imaginary axis.
- The Gauss–Legendre Butcher tableau, and the Newton update $\delta x = -H^{-1}\nabla E$ shown as matrix × vector = vector.

**B. Vectors and fields (meridional plane $(\rho, z)$)**
- **Force balance:** arrows for the gravitational part, the Lorentz part and their sum $\mathcal{A}_i$ on a grid, at fixed $\omega$ and $\tilde q$. A halo orbit is where the sum vanishes. Slider over $\omega$.
- Electric and magnetic field lines of $F_{\mu\nu}$, measured by a ZAMO (locally non-rotating) observer, as streamplots. This shows the Coulomb + dipole structure.
- $\nabla E_\text{eff}$ quiver over the potential map.

**C. Colormaps**
- $E_\text{eff}$ maps with extrema (§4c), plus **3D surface plots** of $E_\text{eff}(\rho, z)$, so wells look like wells.
- Metric diagnostics: $g_{tt}$ (ergoregion where $g_{tt} > 0$), $g_{\phi\phi}$ (causality-violating region where $g_{\phi\phi} < 0$, for $r<0$), $\Delta$ and $\Sigma$.
- Existence/stability maps, Li-style $\mathcal{A}_\theta(\theta,\omega)$ heatmaps and sweep region maps (§4c, §4d).

**D. 3D**
- Orbits (§4c) as tubes, with the ring singularity, ergosurface and horizons (when present) drawn as surfaces.
- **Halo lobes:** isosurfaces $E_\text{eff} = E$ revolved around the axis, rendered as translucent 3D shells. The halo orbit is a ring inside each lobe.
- **Existence volume:** the sweep's halo-exists region as an isosurface in $(a, Q, \tilde q)$ at fixed $L$, rotatable.

**E. Spacetime diagrams**
- **Light cones on a grid in the $(t, r)$ plane** (along the axis or equator) from the null condition. This shows how cones tilt and narrow near the centre, and that over-extremal KN has no horizon where they would tip over.
- **Frame-dragging cones in the equatorial $(r, \phi)$ plane:** the allowed range of $d\phi/dt$ for timelike motion at each $r$. Inside the ergoregion both edges are positive, so everything must co-rotate.
- **Worldlines:** $t(\lambda)$ against $r(\lambda)$ for integrated orbits, overlaid on the light-cone field. A halo orbit is a helix in $(t, \rho\cos\phi, \rho\sin\phi)$, drawn in 3D.
- **Embedding diagram** of the equatorial $t = \text{const}$ slice (surface of revolution with the same intrinsic radial geometry), where it exists, with orbits drawn on it.
- **Carter–Penrose diagrams:** schematic conformal diagrams for sub-extremal KN (horizons, ring) and over-extremal KN (no horizons, timelike singularity), with the regions colour-coded and the scan's orbit locations marked. These are schematic, generated from a hand-specified layout, not computed. 🔒 Hristo checks against a GR textbook (e.g. Hawking & Ellis).

**F. Algorithms (from `--trace`)**
- An animation of Newton iterates walking down the $E_\text{eff}$ landscape to a minimum.
- Integrator comparison: RK4 vs DOPRI vs Gauss–Legendre energy drift on a log scale, plus DOPRI step size vs $\lambda$ (shrinks near the ring).
- Dual numbers: a computational-graph diagram of one expression (e.g. $\Sigma$) with $(v, d)$ shown at every node, showing how derivatives propagate.
- Sweep refinement: sample points coloured by class, with the adaptive refinement concentrating at boundaries.
- Poincaré section $(r, p_r)$ at equator crossings, showing invariant tori for integrable KN. This becomes a chaos detector for any non-integrable model added later.

**G. ML (M10)**
- The surrogate's decision boundary vs true samples, and active-learning picks.
- The symbolic-regression formula overlaid on the data boundary, plus a residual map.

**Milestone tie-in:** each milestone's acceptance includes its matching viz:
- M1: A-matrices and C-diagnostics
- M2: the F dual-number graph
- M3: F integrator comparison and Poincaré section
- M4: E light cones, worldlines and embedding diagram
- M5/M6: C/D potential and lobes, F Newton animation
- M6b: B force balance
- M8: sweep maps and existence volume

`gallery.py` must show all of them by M8.

---

## 4d. Full parameter sweep: looking for new orbit classes

With $M = 1$, KN plus a test particle has **exactly four free parameters**: $a$, $Q$, $\tilde q$ and $L$. Everything else ($E$, $K$, $r_0$, $\theta_0$) is an output. "Sweep all parameters" therefore means: cover this 4D space completely, including the regions earlier papers skipped.

**Ranges (log-scaled where marked):**

| Parameter | Range | Notes |
|---|---|---|
| $a$ | $0$ to $10^3$, log above 1 | include BH cases ($a^2+Q^2 \le 1$) as controls |
| $Q$ | $0$ to $10^3$, log above 1 | $Q < 0$ follows from $(Q, \tilde q) \to (-Q, -\tilde q)$; no need to sweep it |
| $\tilde q$ | $\pm 10^{-2}$ to $\pm 10^{4}$, log in $|\tilde q|$, **both signs** | both attractive ($qQ<0$) and repulsive ($qQ>0$) |
| $L$ | $\pm$, scaled by $\max(1, |\tilde q Q|, a)$ | both prograde and retrograde |

Electron-like parameters are far outside any grid (in geometrised units $|\tilde q| \sim 10^{21}$ and $a \gg Q \gg 1$). Don't try to reach them numerically. Instead, record how the existence regions **scale** at the large end of the log axes, so Hristo can extrapolate analytically. This connects to the Störmer limit.

**Strategy:**

1. **Stage 1 (coarse):** a Latin-hypercube or Sobol sample of ~$10^5$ points in log space, plus a regular coarse grid for the maps. Run the §4 halo finder at each point.
2. **Stage 2 (refine):** wherever neighbouring points differ in class (count or type of stationary points), bisect until the boundary is located to $10^{-4}$ relative.
3. **Record every stationary point**, not only stable halos: equatorial and off-equatorial minima, saddles and maxima, with $E$ and $K$. Unstable halos and saddles are part of the catalogue.
4. **Classify each parameter point by its "signature"**: a sorted list of (type, equatorial or halo, sign of $r$, $E^2 \gtrless 1$). Every distinct signature is an orbit class.
5. **Novelty flags.** Write `novelty_report.md` listing, with example parameters, any point that has:
   - a stable halo with $E^2 \ge 1$ (tests resolution 2 of the Kovář–Li conflict)
   - a stable halo for **repulsive** charge ($qQ > 0$)
   - a stable halo with **retrograde** $L$
   - **more than one** halo pair at the same parameters
   - a halo at $r < 0$ (only after M9)
   - a halo with $\Delta < 0$ somewhere inside it, i.e. in a BH between the horizons
   - any signature not seen in Kovář et al. Figs. 4–7
6. Every flagged point is automatically re-checked by dynamic confirmation (§4 step 7) and the §4b force balance **before** it enters the report. A novelty that fails either check is a bug report, not a result.

🔒 Claude Code reports the estimated runtime of stage 1 on 100 points before launching it. Hristo decides whether to cut ranges.

---

## 5. Milestones and acceptance criteria

| # | Milestone | Acceptance tests |
|---|---|---|
| **M0** | Scaffold: CMake, FetchContent deps, empty test passes, `CLAUDE.md` written, `concepts.hpp` + `registry.hpp` skeletons, `docs/extending.md` stub | Builds and runs `ctest` on Windows and Linux |
| **M1** | `kerr_newman.hpp`, `units.hpp` | $g_{\mu\alpha}g^{\alpha\nu} = \delta_\mu^\nu$ to $10^{-12}$ at 100 random points (BH and naked singularity) · $Q=0$ reduces to Kerr, $a=0$ to Reissner–Nordström, $a=Q=0$ to Schwarzschild · symmetry under $\theta \to \pi - \theta$ |
| **M2** | `dual.hpp` 🎓 | Derivatives of $\sin$, $\sqrt{\ }$, products, quotients exact · $\partial g^{\mu\nu}$, $\partial H$ match finite differences to $10^{-7}$ · nested duals give correct second derivatives of a test polynomial |
| **M3** | `hamiltonian.hpp`, `invariants.hpp`, integrators | Over $10^4 M$ of affine time on a generic bound orbit: DOPRI drift in $H, E, L, K$ < $10^{-9}$ (rtol $10^{-12}$) · Gauss–Legendre $H$ drift bounded (no secular trend) · $\partial H/\partial t = \partial H/\partial\phi = 0$ to machine precision |
| **M4** | Limit tests via `effective_potential.hpp` 🎓 | Schwarzschild ISCO: $r = 6$, $E = \sqrt{8/9}$, $L = \sqrt{12}$ (to $10^{-6}$) · Kerr prograde/retrograde ISCO matches the Bardeen–Press–Teukolsky formula for $a \in \{0.3, 0.5, 0.9\}$ · an equatorial circular orbit found from $E_\text{eff}$ stays circular when integrated ($|\Delta r| < 10^{-8}$ over 100 orbits) · turning points of integrated orbits match roots of $R(r)$ and $\Theta(\theta)$ to $10^{-8}$ |
| **M5** 🔒 | `halo_finder.hpp`, `stability.hpp`, `apps/halo`, `plot_potential.py`. **Gate:** Hristo fills `conventions.md` | Reproduce Kovář et al. Fig. 4b ($\tilde L = 1$, $\tilde q = -5$, $a^2 = 0.6$, $e^2 = 0.95$): the halo minimum appears in the same region of the contour plot. Hristo signs off visually · residual checks of §4 step 5 pass |
| **M6** | Dynamic confirmation (`--confirm`) | Halo orbit from M5 stays bounded for 1000 periods · FFT frequencies match $\omega_r$, $\omega_\theta$ to 1% |
| **M6b** | `force_balance.hpp`, `apps/balance_map`, `plot_balance_map.py`, `plot_families.py` | The §4b cross-check passes for all M5 halo orbits · reproduce the qualitative layout of Kovář Fig. 7 ($\theta = 1.1$, $a^2 = 0.4$). Hristo signs off visually |
| **M6c** | **Extensibility proof:** add dyonic KN (magnetic charge $P$) purely through the plug-in points of §2b. 🔒 Hristo checks the potential $A = -\frac{Qr}{\Sigma}(dt - a\sin^2\theta\,d\phi) - \frac{P\cos\theta}{\Sigma}\left(a\,dt - (r^2+a^2)\,d\phi\right)$ with $\Delta = r^2 - 2Mr + a^2 + Q^2 + P^2$ | `git diff` of the core (`hamiltonian`, `halo_finder`, integrators, scan) is **empty** · generic tests pass for the new model · $P = 0$ reproduces KN results · halo orbits appear for $a = 0$, $P/M = 0.6$, $q/m = -1$ with the qualitative $\theta(r)$ shape of **Li et al. Fig. 2**. This is also a physics check, against a case where halos are known to exist |
| **M7** | Control case Li et al.: $a = Q = 0.5$ (sub-extremal BH) | Scan over $\tilde q$, $L$ outside the outer horizon. Report whether any stable halo with $E^2 < 1$ is found (expected: none). Log the result either way; a disagreement is a finding, not a bug, once checked |
| **M8** | `scan.hpp`, `apps/scan`, OpenMP, `plot_regions.py`. Full sweep per §4d | Stage 1 (coarse, all four parameters, log axes) completes and is resumable · stage 2 refinement runs near every class boundary · output is the full stationary-point catalogue + `novelty_report.md` · region maps of halo exists (y/n), $\min E$, fraction with $E^2 \ge 1$ |
| **M9** | Optional: $r < 0$ sheet | Allow crossing the disk $r = 0$, $\theta \ne \pi/2$. Detect the causality-violating region $g_{\phi\phi} < 0$ and flag it. Extend the halo search to $r < 0$ |
| **M10** | ML export (Python, later) | `python/ml/` loads the scan CSV, trains a classifier (halo exists) with active-learning suggestions written back as a config, then runs symbolic regression (PySR) on the boundary $\tilde q_\text{crit}(a, Q, L)$ |

**Order is strict up to M6.** Don't start the scan (M8) before M5 has been signed off; that's where convention bugs show up.

---

## 6. Config format (example `configs/kovar_fig4b.json`)

```json
{
  "spacetime": { "M": 1.0, "a2": 0.6, "Q2": 0.95, "convention": "kovar2008" },
  "particle":  { "qt": -5.0, "L": 1.0, "mu": 1.0 },
  "search":    { "r_min": 0.05, "r_max": 20.0, "Nr": 200,
                 "theta_min": 0.05, "Ntheta": 100 },
  "integrator":{ "type": "gauss_legendre", "h": 1e-3, "lambda_max": 5e4 },
  "events":    { "eps_ring": 1e-6, "eps_axis": 1e-4, "r_escape": 1e3 },
  "output":    { "dir": "data/kovar_fig4b" }
}
```

`units.hpp` converts `a2`, `Q2` and convention-specific charge scalings into internal $(a, Q, q)$. That conversion is the only place convention knowledge lives.

---

## 7. Learning tracks for Hristo 🎓

These are small, self-contained pieces that are good to write or rewrite yourself. Each already has tests from Claude Code, so you know when you're done.

1. **`dual.hpp`.** The core trick of the whole code. About 80 lines.
2. **`rk4.hpp`.** Write a generic `step(f, y, h)` and see conservation drift on a Schwarzschild orbit.
3. **`effective_potential.hpp`.** Turn §1.4 into code. Compare it with your own derivation of $R$ and $\Theta$.
4. **The Schwarzschild ISCO test.** Your first physics validation.
5. **`plot_potential.py`.** Contour plots of $E_\text{eff}$ build intuition for where halo orbits live.

---

## 8. Risks and things Claude Code must flag, not fix silently

- **A convention mismatch with Kovář et al.** is the top risk. Symptom: Fig. 4b doesn't reproduce. Stop and report; don't tune parameters until it matches.
  - **Already observed (2026-12-09 Python prototype):** taking $a = \sqrt{0.6}$, $Q = \sqrt{0.95}$, $\tilde q = -5$, $L = 1$ literally in the §1.4 formula gives **only an equatorial minimum**, at $r \approx 1.22$ with $E \approx -1.55$, and **no halo minimum**. Before M5, find out whether this comes from Kovář's charge/potential scaling, a sign convention ($W_\text{eff}$ may be defined differently, e.g. via $E^2$ or with $\tilde q$ entering differently), or an error in §1.4. Also check the $r < 0$ sheet. The metric itself checked out ($g\,g^{-1} = I$).
- **The second branch of $E$** (negative root, $p^t < 0$) is unphysical for particles. Never use it, but count how often $D < 0$ occurs so forbidden regions are visible.
- **Near the ring** ($\Sigma \to 0$), stiffness may make DOPRI step sizes collapse. Log this and stop the orbit rather than pushing through.
- **Near the axis**, the $1/\sin^2\theta$ terms blow up. Halo orbits sit away from the axis, so a stop condition is enough.
- **The Li et al. assumption $E^2 < 1$:** always record $E$. The decisive column is `E2_lt_1`.
- **Scan cost:** estimate runtime on 100 points first and report before launching a full scan.

## 9. References used in this brief

- Kovář, Stuchlík & Karas, *Class. Quantum Grav.* 25, 095011 (2008), arXiv:0803.3155. Halo orbits; Fig. 4b benchmark.
- Li, Del Grosso & Kaplan, arXiv:2511.18821 (2026). Non-existence claim; control case.
- Hackmann & Xu, *Phys. Rev. D* 87, 124030 (2013), arXiv:1304.2142. Analytic KN charged orbits (optional extra benchmark).
- Bardeen, Press & Teukolsky, *ApJ* 178, 347 (1972). Kerr ISCO formula.
