# Validation log

One entry per milestone: what was tested, the numbers obtained, the tolerances used.

## M0: Scaffold
Date: 2026-12-09. Toolchain: MSVC 19.50 (VS 18 Community) + Ninja + CMake, Windows 11, RelWithDebInfo.

- Configure, FetchContent of Eigen 3.4.0, nlohmann/json 3.11.3, Catch2 3.5.4: OK. OpenMP detected.
- Clean rebuild (111 steps): 0 warnings, 0 errors (Eigen included as SYSTEM to hide its own C5054 warning).
- `ctest`: 3/3 pass (Eigen 4x4 product; JSON parse; registry empty and unknown model throws `std::runtime_error`).
- Tolerances: none (no physics yet).
- NOT verified: Linux/WSL build (no compiler/WSL checked here); MinGW; Debug preset (`debug`) not run.
