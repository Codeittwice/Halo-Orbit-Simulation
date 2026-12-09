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
