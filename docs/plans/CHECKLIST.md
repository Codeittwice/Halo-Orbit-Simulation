# Progress checklist (updated as each step finishes)

Source: [PLAN.md](PLAN.md). Rule: stop after each stage for review.

## M0 Scaffold
- [x] git init, branch m0-scaffold, remote
- [x] CMakeLists, presets, .gitignore
- [x] concepts.hpp, registry.hpp skeletons
- [x] CLAUDE.md, docs/extending.md, conventions.md, validation_log.md
- [x] build + ctest on Windows (MSVC + Ninja): 3/3 pass, 0 warnings
- [x] commit + push
- [ ] report, user green light

## M1 Metric + units
- [x] units.hpp  - [x] kerr_newman.hpp  - [x] kn_charge.hpp  - [x] registry lines
- [x] tests (g g^-1, limits, symmetry, units, generic)  - [x] mutation test of the tests
- [x] apps/inspect (point, grid + sidecar)  - [x] heatmaps + diagnostics, looked at
- [ ] user review / green light for M2

## M2 Dual numbers
- [x] dual.hpp  - [x] tests (38 cases)  - [x] explain + notebook 01  - [x] reviewer (7 real findings fixed)
- [x] mutation tests (11 deliberate bugs caught)  - [x] dual_trace + graph figures
- [ ] user review / green light for M3

## M3 Hamiltonian, invariants, integrators
- [x] hamiltonian/invariants/state  - [x] rk4  - [x] dopri5  - [x] gauss_legendre  - [x] events/io/apps/orbit
- [x] 🔒 R, Theta derived by user  - [x] drift tests  - [x] reviewer

- [ ] user review / green light for M4
- [ ] user gate: own derivation of R and Theta (still open)
- [x] Visual Studio Open-Folder + release preset + install target (user request, written; VS not opened)

## M4 Effective potential + limits
- [x] effective_potential.hpp  - [x] ISCO tests (Schwarzschild, Kerr)  - [x] circular-orbit and turning-point tests  - [x] reviewer

## M5 Halo finder + stability (🔒 conventions first)
- [x] conventions.md filled  - [x] halo_finder  - [x] stability  - [x] apps/halo, plot_potential  - [x] Kovar Fig 4b  - [x] reviewer

- [ ] user gate: conventions.md; Fig. 4b visual sign-off (literal parameters give only an equatorial minimum at L=1; halo family exists for L < 0.94)

## M6 Dynamic confirmation  - [ ] --confirm  - [ ] FFT within 1%
## M6b Force balance  - [ ] 🔒 Lorentz sign  - [ ] cross-check  - [ ] Kovar Fig 7
## M6c Dyonic KN  - [ ] 🔒 potential  - [ ] empty core diff  - [ ] Li Fig 2 shape
## M7 Li control case  - [ ] scan + report
## M8 Full sweep  - [ ] 🔒 runtime estimate  - [ ] stage 1  - [ ] stage 2  - [ ] catalogue + novelty report  - [ ] region maps + gallery
## M9 Optional r<0 sheet
## M10 ML export
