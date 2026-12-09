# Autonomous run log (started 2026-12-09, after "M3 reviewed")

## Instructions from the user (2026-12-09)
"Continue building until everything is done or credits are over. Keep a detailed log of what was
accomplished and what issues arose, where we are with the plan. Do not wait for my permission to go
to the next stage." (Also: make the project easy to run/debug in Visual Studio and ship an executable: done at M3.)

## Rules I keep while unattended
- One branch per stage, stacked on the previous one, pushed to the approved remote only.
- NO merge to main, NO tags, NO releases (each needs a fresh yes).
- NO installs (pip, compilers). Anything needing one is listed below instead.
- Tolerances are never loosened; failures are recorded as findings, not hidden.
- 🔒 gates that only the user can settle are NOT guessed: I build around them (so either answer works)
  and list them under "Needs your confirmation".
- Reviewer agent on M4 and M5 (core-touching), as agreed.

## Status table (updated after every step)
| Stage | State | Branch | Notes |
|---|---|---|---|
| M0 scaffold | done, user-reviewed | m0-scaffold | |
| M1 metric | done, user-reviewed | m1-metric | |
| M2 dual numbers | done, user-reviewed | m2-dual | |
| M3 integrators | done, user-reviewed | m3-integrators | VS + release preset added |
| M4 effective potential | done (reviewed by agent, mutation-tested, 69 tests) | m4-potential | awaiting user look; not blocking |
| M6 confirm / M6b balance / M6c dyonic / M7 Li control / M8 scan | done (see log sections); M8 novelty UNRESOLVED | m6-confirm .. m8-scan | |
| M5 halo finder | done (reviewed, 10+2 mutations killed, 78 tests); Fig 4b literal NOT reproduced, halo family found at L < 0.94 | m5-halo | gate: conventions.md open |
| M6 / M6b / M6c | not started | | M6b gate: Lorentz sign; M6c gate: dyonic potential |
| M7 Li control | not started | | |
| M8 scan | not started | | gate: runtime estimate |
| M9 r<0 (optional) | not started | | |
| M10 ML | not started | | needs pip: asks first |

## Decisions I took (low stakes)
- (none yet)

## Needs your confirmation (high stakes / only you can settle)
- 🔒 Your own derivation of R and Θ (M3 gate) is still open. R, Θ, K are implemented as written in PLAN §1.3 and used only as checks.

## Needs your confirmation (added during M5)
- 🔒 conventions.md (Kovar 2008 Sec. 2) is still empty, so `kovar2008` is not implemented and Fig. 4b is not reproduced literally. FINDING: with the literal parameters (a^2=0.6, Q^2=0.95, q~=-5) in the internal convention, halo minima exist for L < L_crit (about 0.94) and the PLAN value L = 1 is ~6% past the bifurcation. A small convention difference (scale of L~, q~ or e^2) would place Fig. 4b inside the halo region. Please compare with Kovar's definitions (see docs/validation_log.md, M5 section, and data/m5/fig/bifurcation.png).

- 🔒 Lorentz sign (M6b): implemented as in PLAN 4b (A_i = 1/2 ut^2 d_i G + qt F_{i nu} u^nu); the like-charges-repel test and the E_eff cross-check both pass, so the sign is consistent with the Hamiltonian convention. Please still eyeball it.
- Kovar Fig. 7 qualitative layout (theta=1.1, a2=0.4) cannot be signed off before conventions.md.

- 🔒 Dyonic potential/Delta (M6c): implemented literally from PLAN; please compare. Design finding: halo_finder only searches theta <= pi/2 (mirror symmetry), which the dyonic field breaks; a real fix is a small core edit (theta_max in SearchConfig) that I did NOT make because M6c is defined as "no core edits". Say yes if you want it.

- M8 follow-up done: failures traced to finder flat-valley artefacts and harness limits (see validation_log M8 follow-up); now 11 of 15 examples confirmed, 4 inconclusive, 0 failed. Still candidates for your review. Decision needed from you: (1) accept a smaller/other confirmation criterion? (I did NOT tune it further), (2) whether to tighten `equatorial_tol` or the finder for flat large-r potentials, (3) whether the stage-1 ranges should be cut (runtime was only ~4.5 min).
- M9 (r<0 sheet): not started, optional per plan, needs your yes. M10 (ML) needs pip installs: not started, needs your yes.

## Issues that arose
- M4: reviewer found NaN->derivative-0 bug in forbidden cells (fixed + tested). A test input (r=8 for a=0.9 retrograde, inside the ISCO) was wrong, not the code.
- M4: literal PLAN §8 parameters give only an equatorial E_eff minimum again (min E_eff = -1.545, matches prototype); see M5.

## Log
### M4 (started)
- Branch m4-potential created from m3-integrators. Wrote rootfind.hpp, effective_potential.hpp (E_eff via the generic Hamiltonian pieces, gradient/Hessian via duals, circular-orbit and ISCO finders).

### M4 (finished)
- effective_potential.hpp, rootfind.hpp, apps/potential_map, viz/potential.py, viz/spacetime.py, docs/explain/effective_potential.md, notebooks 02 and 03, configs/m4_*.json.
- 69 tests pass. 8/8 mutations killed. Acceptance (Schwarzschild ISCO, Kerr BPT ISCO a=0.3/0.5/0.9 both senses, 100-orbit circular stability <1e-8, turning points <1e-8) all met without tolerance changes.
- Not done: Carter-Penrose diagrams (needs your layout check; deferred to the viz pass, listed under Needs your confirmation).

### M5 (finished)
- halo_finder.hpp, stability.hpp, apps/halo (+ --trace), configs (kovar_fig4b_literal, halo_demo_saddle, m5_potential_L05), viz (potential overlay, bifurcation), tools (qscan, lscan), docs/explain/halo_finder.md.
- 78 tests; frequencies validated against Kerr closed forms (equator) and against an E_eff-Hessian route (off-equator halo).
- KEY RESULT: pitchfork bifurcation at L_crit ~ 0.943 for a^2=0.6, Q^2=0.95, q~=-5; stable halo minima for L < L_crit.
- Open: Fig. 4b acceptance ("Hristo signs off visually") waits for you and for conventions.md.

### M6 (finished, branch m6-confirm)
- fft.hpp, confirm.hpp, `halo --confirm`, observer-stop in integrate_orbit, tests (84 total). Halo orbit confirmed dynamically (FFT within 1e-7 of Jacobian); saddle control diverges at the Jacobian rate. Notebook 05 skipped (not run-verified anyway); mutation test of M6 not done.

### M6b (finished, branch m6b-balance)
- force_balance.hpp, apps/balance_map (modes A/B), viz/balance.py, configs m6b_*. Cross-check passes both directions. 88 tests. Not done: plot_families.py, ZAMO field-line figure.

### M6c (finished, branch m6c-dyonic)
- dyonic_kn.hpp, kn_dyonic.hpp, registry lines, tests (92 total). Core diff empty. a=0, P=0.6, qt=-1: stable halos with E<1 found and dynamically confirmed (L in [-5,-3.4]).

### M7, M8 (finished, branches m7-li-control, m8-scan)
- M7: 1025 (qt, L) points at a=Q=0.5 outside the horizon: no stable halo, as expected.
- M8: scan.hpp, apps/scan (stage 1, time, refine, novelty), regions plots, gallery; 100k points in 271 s; 3584 with a stable halo; novelty candidates mostly fail the automatic re-check (unresolved). 95 tests.
