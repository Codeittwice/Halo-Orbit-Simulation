# Validation log

One entry per milestone: what was tested, the numbers obtained, the tolerances used.

## M0: Scaffold
Date: 2026-12-09. Toolchain: MSVC 19.50 (VS 18 Community) + Ninja + CMake, Windows 11, RelWithDebInfo.

- Configure, FetchContent of Eigen 3.4.0, nlohmann/json 3.11.3, Catch2 3.5.4: OK. OpenMP detected.
- Clean rebuild (111 steps): 0 warnings, 0 errors (Eigen included as SYSTEM to hide its own C5054 warning).
- `ctest`: 3/3 pass (Eigen 4x4 product; JSON parse; registry empty and unknown model throws `std::runtime_error`).
- Tolerances: none (no physics yet).
- NOT verified: Linux/WSL build (no compiler/WSL checked here); MinGW; Debug preset (`debug`) not run.

## M1: Kerr-Newman metric + units
Date: 2026-12-09. MSVC 19.50 + Ninja, RelWithDebInfo. 18 test cases, 5193 assertions, all pass; 0 compiler warnings.

| Check | Numbers | Tolerance |
|---|---|---|
| g g^-1 = I, 100 seeded random points, black holes (a^2+Q^2<0.95, r from r_+ + 0.05 to 30) | max error 1.6e-15 | 1e-12 |
| same, 100 naked points (a^2+Q^2>1.05, r in [0.3, 30]) | max error 6.7e-16 | 1e-12 |
| Kerr limit (Q=0): a in {0,.3,.9,1.7}, 3 radii, 4 angles vs textbook BL form | all agree | 1e-13 rel |
| Reissner-Nordstrom (a=0): Q in {.2,.6,1.4} vs f = 1-2/r+Q^2/r^2 | all agree | 1e-13 rel |
| Schwarzschild (a=Q=0): g and closed-form g^-1 | all agree | 1e-13 rel |
| Full KN: alternative g_phiphi form; closed-form g^-1 vs numerical matrix inverse | agree | 1e-13; 1e-10 rel |
| theta -> pi - theta symmetry of g, g^-1 | holds | 1e-12 |
| Delta > 0 on r in [0,30] (naked), Delta(r_+) = 0 (BH) | holds, |Delta(r_+)| < 1e-14 | n/a |
| units: a/a2, Q/Q2, both-given rejected, kovar2008 gate closed, unknown convention rejected | pass | exact |
| generic suite over every registered spacetime (5 parameter sets) and field (3 sets) | pass | per test |

Domain choices (documented, not tuned to pass): r >= 0.3 for naked points (ring at r=0, theta=pi/2); theta in [0.1, pi-0.1] (1/sin^2 theta terms).

**Instrument check (mutation test).** Deliberately broke the code twice and confirmed the tests catch it: (1) sign flip of a^2 sin^2 in g^phiphi -> 3 test cases fail; (2) dropped Q^2 from g_tt -> 4 test cases fail. Then restored the file (byte-identical to the original, hash checked) and 18/18 pass again. A first attempt reported "all pass" under both mutations; that was a broken harness (the rebuild never ran), not blind tests.

**Hand checks.** At a=0.8, Q=0.7, r=1.5, theta=1: Sigma = 2.4368, Delta = 0.38, A_t = -0.4309 by hand, equal to `inspect` output. g_tt = +0.030 (inside the ergoregion), matching the figure.

**Physics noted from the figures (not assumed).** For Q != 0, g_phiphi < 0 on a small region near the ring on the equatorial side where 2 M r < Q^2 (closed timelike curves, even at r > 0). Measured: for a=0.8, Q=0.7 the largest r with g_phiphi < 0 is 0.218, below the Q^2/2 = 0.245 bound. This is relevant to M9 and to how close to the ring the halo search may go.

**Figures looked at** (data/m1/fig, git-ignored): matrices (g, g^-1, product) for naked and BH points; diagnostics (Sigma, Delta, g_tt ergoregion, g_phiphi) for both, plus a zoom near the ring.

**NOT verified:** Linux/WSL, MinGW, Debug preset. Interactive Plotly sliders (catalogue A "slider") are not built: plotly/pandas are not installed and I do not install without asking; static figures only. Dual-number instantiation of `g<Scalar>` is untested until M2.

## M2: Dual numbers
Date: 2026-12-09. MSVC 19.50 + Ninja, RelWithDebInfo. 38 test cases, 5781 assertions, all pass; 0 compiler warnings.

| Check | Numbers | Tolerance |
|---|---|---|
| sin, cos, sqrt, product, quotient, composite sin(x^2)/sqrt(1+x): derivative vs calculus | exact | 1e-15 / 1e-14 rel |
| same with NON-unit inner derivative (2.5), and every operator (+= -= *= /= < <= > >= abs) | exact | 1e-15 |
| nested second derivatives: cubic, x sin x, sqrt, cos, 1/x | exact | 1e-14 rel |
| Sigma first derivatives (2r, -a^2 sin 2 theta) at 200 random points, 4 spins | exact | 1e-14 rel |
| Sigma second derivatives (nested) | exact | 1e-14 rel |
| mixed partial d2(x y^2)/dxdy via seed_inner/seed_outer | 2y exactly | 1e-15 |
| mixed Hessian entry d2H/drdtheta of the toy Hamiltonian: roles swapped give the same number; vs FD of dual first derivative | agree | 1e-12; 1e-6 rel |
| dual dg, dg^-1 (d/dr, d/dtheta) vs central FD, 200 random points x 5 parameter sets | worst gap/tolerance 0.050 (g), 0.178 (g^-1); plain relative gap 1.2e-7 (g), 1.8e-8 (g^-1) | gap <= 1e-7 \|deriv\| + 10 eps \|f\| / h |
| toy H: dH/dr, dH/dtheta vs FD; dH/dt = dH/dphi = 0 exactly; dH/dp_mu = g^{mu nu} pi_nu | agree; exact 0 | 1e-7; 0; 1e-13 |
| Eigen: sum, scalar product, trace, 2x2 determinant and inverse of Dual matrices | exact | 1e-14 |
| dual_trace: trace of Sigma vs `KerrNewman::Sigma<Dual>`, 400 random runs (two seeds) | bit-identical, 0 mismatches | exact |

**FD tolerance, a diagnosed decision (not a loosened one).** After a reviewer pointed out that scaling by max(1,|value|) made the FD check effectively absolute, I made it stricter (relative to each entry, floor 1e-3). That produced a gap of 1.19e-7 vs the old 1e-7 limit. Diagnosis: the entry was d Sigma/d theta = -0.0104 of a function of size r^2 ~ 500, where the finite difference's own rounding noise is eps |f| / h ~ 5e-9 (observed gap 1.2e-9). The dual value was exact. So the tolerance now models the finite difference's error: 1e-7 relative to the derivative plus 10 eps |f| / h. Where the FD is blind (small derivative of a large function) the exact Sigma' test above covers it. The tolerance for any dual-vs-calculus comparison was not touched.

**Instrument check (mutation tests), seven deliberate bugs, all caught:**
| Mutation | Failing test cases |
|---|---|
| (round 1, original suite) quotient rule drops q b.d | 7 |
| (round 1) cos loses its minus | 5 |
| (round 1) product rule uses a.d b.d | 9 |
| (round 1) variable2 seeds inner wrongly | 4 |
| (round 2, strengthened suite) cos drops inner factor a.d | 8 |
| sqrt drops inner factor a.d | 1 |
| sqrt(0) guard disabled | 1 |
| seed_outer made equal to seed_inner | 2 |
| isfinite ignores the derivative | 1 |
| abs forgets to flip negatives | 2 |
| sin derivative uses sin instead of cos | 8 |
File restored after each round (all 38 pass). Two compile-time guards cannot be unit-tested and were checked by compiling snippets: `variable(2)` -> static assertion (C2338); passing a `Dual<double>` where a nested dual is expected -> C2664; a control snippet compiles.

**Independent review (read-only agent, saw only the files, not my reasoning).** Findings and what I did:
| # | Finding | Verdict | Action |
|---|---|---|---|
| 1 | `variable(int)` builds `Dual<int>`, truncates silently | real | static_assert in `Dual`; compile-checked |
| 2 | `variable2` on two inputs gives H_ii + 2H_ij + H_jj; no mixed helper | real | `seed_inner`/`seed_outer`, tests, doc |
| 3 | `D` silently lifted to a constant inside `DD` code | real | `explicit` constructor when T is a Dual; static_asserts |
| 4 | `sqrt(constant 0)` gives NaN derivative | real | failing test first (confirmed failing), then guard; seeded zero still infinite |
| 5 | no `isfinite/isnan/isinf`, NaN invisible in `d` | real | overloads (recursive), Eigen `allFinite` tested |
| 6 | `dual_trace` multiplication order differs from the library (1-ulp mismatch possible); unchecked `stod`/file open | real, latent | same order as library; 400 random bit-exact runs; error handling |
| 7 | abs at 0 undocumented; no unary +; name hiding of `std::sin`; Mat<D>*Mat<double> maybe needs traits | minor | documented + tested abs/unary +; hiding documented; mixed-scalar Eigen products NOT checked (listed below) |
| gaps | cos/sqrt chain factor, `-= /= <= >=`, abs, weak FD floor, dH/dt==0 passes if derivative dropped, no Hessian, no NaN, no int, no D/DD, little Eigen | real | all added (see tests) |
Not acted on: quotient by an exact zero still yields a NaN derivative (the value is already infinite; a real singularity).

**Visual check.** `docs/explain/fig/dual_graph.png` (d/dr) and `dual_graph_theta.png` (d/dtheta) and `dual_vs_fd.png` looked at; numbers checked by hand: dSigma/dr = 2r = 3, dcos = -sin(1) = -0.84147, dcos^2 = -sin(2) = -0.9093, d(a^2 cos^2) = -0.58195, best FD error 5.3e-12 vs exactly 0 for the dual. Notebook `notebooks/01_dual_numbers.ipynb`: all code cells executed as plain Python (Jupyter is not installed) and gave the expected numbers.

**NOT verified / not done:** Linux/WSL, MinGW, Debug preset; the notebook inside Jupyter; the optional `sympy_check.py` (sympy not installed, not requested); `Matrix<Dual> * Matrix<double>` (mixed scalar types) in Eigen; interactive Plotly graph.
