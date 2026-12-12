# CLAUDE.md: Kerr–Newman halo-orbit simulator

Source of truth: [PLAN.md](PLAN.md) (copy with ticked checklist in `docs/plans/`). Read it before changing anything.
Work style: the `/my-workflow` skill (staged, gated, verified, logged in the repo).

## Current status
- Branches: all stages merged into `main` (user yes, 2026-12-09); stage branches kept. Stage: **M8 built, novelty candidates partly confirmed** (branches m5-halo .. m8-scan, all pushed); M9 optional (needs yes), M10 needs pip (ask). Autonomous mode per the user (docs/AUTONOMOUS_LOG.md). Open gates: conventions.md (kovar2008; Fig 4b not reproduced at L=1), R/Theta derivation, Lorentz sign, dyonic potential, Carter-Penrose layout, novelty-check disagreement (validation_log M8).
- Rule: stop after every stage, report (built / verified / **not verified** / questions / how to test by hand), wait for the green light.

## Standing agreements
- Root = this folder. Layout follows PLAN §3.1.
- Git: one feature branch per stage, logical commits. Push only to `https://github.com/Codeittwice/Halo-Orbit-Simulation.git` (user-approved). Merging to main, tags and releases each need a fresh yes. Do not commit `.claude/`.
- Agents: one independent read-only reviewer on core-touching stages (M2–M5). No agent army.
- Ask before installing anything (pip, compilers). FetchContent downloads of Eigen, Catch2 and nlohmann/json are what PLAN §2 specifies.
- Never silently change a convention. Ask first.
- User gates (🔒): conventions before M5, own derivation of R and Θ (M3), Lorentz sign (M6b), dyonic potential (M6c), Carter–Penrose layout, stage-1 scan runtime (M8).
- Order is strict up to M6. No scan (M8) before M5 is signed off.
- 🎓 tasks: implement plus `docs/explain/<topic>.md`, unless the user says "leave X for me" (then signatures, `// TODO(Hristo)` body, failing tests).

## Code rules (PLAN §2)
- C++20, CMake ≥ 3.20, header-mostly. Deps via FetchContent only: Eigen 3.4, Catch2 v3, nlohmann/json, optional OpenMP.
- Must build on Windows (MSVC or MinGW, Ninja) and Linux/WSL. No POSIX-only calls.
- Readability first (the user is learning from this code). One concept per header. Names match the maths (`Sigma`, `Delta`, `pi_phi`). Every physics function carries a comment citing the PLAN equation, e.g. `// PLAN §1.4`. No template metaprogramming beyond the `Scalar` template, the §2b concepts and the registry `std::variant`.
- Every function that evaluates physics is templated on `Scalar` so the same code runs with `double` and `Dual`. No hand-coded derivatives anywhere.
- Tests before or together with each module. A milestone is done only when its acceptance tests pass.
- Clear over fast until M8. Optimise only with a profiler.
- After each milestone append to `docs/validation_log.md`: what was tested, numbers, tolerances.
- Never loosen a tolerance or change a test's conditions to make something pass. Mark draft, record numbers, tell the user.
- Expected values come from theory or a second implementation, never from the program's own output.

## Extensibility (PLAN §2b)
Adding a metric, field, integrator, observable or sweep variable = one new file plus one registry line, no core edits. Concepts, not virtuals. `registry.hpp` is the only list of models. Metric and field are separate objects. Output CSVs get a JSON sidecar (model names, parameters, config, git hash, `schema_version`, columns); Python reads columns by name. No magic numbers in the core. See `docs/extending.md`.

## How to build and test (Windows)
From a "x64 Native Tools" / `vcvars64.bat` environment (no compiler is on the plain PATH):
```
cmake --preset msvc-ninja
cmake --build build
ctest --test-dir build --output-on-failure
```
From plain PowerShell, one line (VS 18 Community):
```
cmd /c '"C:\Program Files\Microsoft Visual Studio\18\Community\VC\Auxiliary\Build\vcvars64.bat" && cmake --preset msvc-ninja && cmake --build build && ctest --test-dir build --output-on-failure'
```
Inspect and figures (from the repo root, after building):
```
build\apps\inspect.exe point configs\kn_naked.json 1.5 1.0 data\m1\point.json
build\apps\inspect.exe grid configs\kn_naked.json 300 200 0.02 6.0 data\m1\grid.csv
cd python
python -m viz.matrices --json ../data/m1/point.json --out ../data/m1/fig/matrices.png
python -m viz.diagnostics --csv ../data/m1/grid.csv --out ../data/m1/fig/diagnostics.png
```
Linux/WSL: same presets, with a system g++ and the `-G Ninja` generator. **Not verified yet.**

### Visual Studio (debugging and contributing)
File > Open > Folder... > this `Simulation` folder (no .sln needed: VS reads `CMakeLists.txt` and `CMakePresets.json`).
- Pick the configuration `x64 Debug (use this for stepping in Visual Studio)` in the toolbar, then Build > Build All.
- Run or debug any app (`orbit`, `inspect`, `halo`, `potential_map`, `balance_map`, `scan`) from the startup-item dropdown; `launch.vs.json` supplies the example arguments (output goes to `data/vs/`, which is git-ignored).
- Tests: Test Explorer lists every Catch2 case (CTest). Breakpoints work in the headers.
- Add a model/integrator: see `docs/extending.md`; the only list of models is `registry.hpp`.

### Release executable (for using the finished project)
```
cmd /c '"C:\Program Files\Microsoft Visual Studio\18\Community\VC\Auxiliary\Build\vcvars64.bat" && cmake --preset release && cmake --build build-release && cmake --install build-release'
```
Creates `dist/` with `bin\*.exe`, `configs\`, `python\viz\`. The executables are standalone (no compiler needed to run them), e.g. `dist\bin\orbit.exe dist\configs\orbit_generic.json out.csv`. `dist/` and `build-release/` are git-ignored; each later stage adds its apps to `apps/CMakeLists.txt` `install(TARGETS ...)`.

## Native research GUI (halo_gui)
`build\gui\halo_gui.exe` (also `dist\bin\halo_gui.exe`): Dear ImGui + ImPlot + GLFW window on the validated core (`gui/compute.hpp` only calls the core; `gui/halo_gui.cpp` draws). Tabs: Landscape (E_eff map in rho-z), Points (table, Newton trace), Confirm (Gauss-Legendre + FFT vs Jacobian), Integrator (rk4/dopri5/gauss_legendre, drift of H/E/L/K, Poincare), Scan (bifurcation over L/q/a/Q/P, all CPU threads), Help. Exports write CSV + JSON sidecar to `data/gui/`; Save/Load config reads the same JSON as `halo`/`orbit`. Headless check: `halo_gui.exe --selftest out.txt` (reference numbers, confirm, all three integrators). `--tab N` opens tab N and starts its computation (used for screenshots). Deps (ImGui v1.91.5, ImPlot v0.16, GLFW 3.4) via FetchContent in `gui/CMakeLists.txt`, user-approved 2026-12-12; `-DHALO_BUILD_GUI=OFF` skips it. Windows/MSVC only so far.

## Open bugs
- M8 follow-up: finder gives duplicate roots in flat valleys (hess_eig1 ~ 1e-10, large r); novelty step excludes them. 4 novelty candidates INCONCLUSIVE (Gauss-Legendre solve fails). See docs/validation_log.md.

- GUI lessons (2026-12-12): ImPlot needs an OpenGL >= 3.2 context (vtx offset) or lines beyond 64k vertices silently vanish (GL 3.0 truncated the confirm plot); use a DPI-aware capture (SetProcessDPIAware) or PrintWindow crops the window; a locked workstation gives blank (white) captures; a GUI-subsystem exe does not block PowerShell (use Start-Process -Wait); a VS update can delete cl.exe and VS's bundled Ninja and leave a stale CMakeCache (delete CMakeCache.txt and CMakeFiles, pass -DCMAKE_MAKE_PROGRAM to the winget ninja if VS's is gone).

## Known risks (PLAN §8)
- Convention mismatch with Kovář et al. is the top risk. The 2026-12-09 Python prototype with literal parameters (a²=0.6, Q²=0.95, q̃=−5, L=1) gave only an equatorial minimum at r≈1.22 and no halo. Stop and report if it recurs; do not tune parameters.

## Lessons
- Mutation runs of the whole test suite can hang (a mutated integrator looped > 10 min): give tests a timeout; never run `cmd /c` from the Bash tool (it opens an interactive cmd and silently does nothing).
- Residual checks must not be algebraic identities (p_theta^2 - Theta is 0 by construction when K is built from p_theta); normalise cancelling residuals by the size of their terms.
- The plain PowerShell PATH has no compiler; always go through `vcvars64.bat` (it prints a harmless `vswhere.exe not recognized` line).
- PowerShell `>` redirection writes UTF-16 with a BOM; apps take an output-file argument instead. Do not rebuild from Git Bash with `cmd //c ... &` (it silently did not rebuild once and made a mutation test look blind). After restoring a file with `Copy-Item`, touch it (old mtime = Ninja skips the rebuild).
- Passing tests on first try is not proof: mutate the code and check they fail (done for M1, see validation_log).
- Field and metric share a, Q through one config block (`inherit_params` in registry.hpp), so the numbers have one source.
- Independent review of M2 found 7 real defects in code that passed its own tests; reviewer-found gaps are listed in validation_log. Lesson: test chain-rule code with NON-unit inner derivatives, and test the cheap failure modes (NaN, int, silent lifts), not only values.
- A finite-difference check needs the FD's own error model (eps |f| / h), not a bare relative tolerance; where the FD is blind, add an exact analytic test.
- Second derivatives: `variable2` only for one variable's f''; mixed partials need `seed_inner`/`seed_outer` (see docs/explain/dual.md).
- Eigen 3.4 emits warning C5054 under MSVC 19.50; include it as SYSTEM, do not silence our own warnings.

- A confirm criterion that is not scale-aware gives false negatives: judge boundedness by amplitude growth, not by a fixed multiple of delta (M8).
- E^2 < 1 is meaningless for E < -mu; use E < mu for "bound" (M5 review, M8).
- On this machine PowerShell scripts need `-ExecutionPolicy Bypass`.

- Standalone explorer: open `app/halo_explorer.html` (or `dist/halo_explorer.html`) in any browser, no server. Edit `app/core.js` / `app/template.html`, then `python app/build.py`. The JS core is a finite-difference port of the C++ (halo preset reproduces r=1.11193, theta=0.692663, E=-1.87231); the C++ stays the validated reference.
