add_executable(halo_tests
  test_smoke.cpp
  test_units.cpp
  test_dual.cpp
  test_kerr_newman.cpp
  test_spacetime_generic.cpp
  test_integrators.cpp
  test_effective_potential.cpp
  test_halo_finder.cpp
  test_confirm.cpp
  test_force_balance.cpp
  test_dyonic.cpp
  test_scan.cpp)
target_link_libraries(halo_tests PRIVATE halo Catch2::Catch2WithMain)

include(CTest)
include(Catch)
catch_discover_tests(halo_tests PROPERTIES TIMEOUT 180)
