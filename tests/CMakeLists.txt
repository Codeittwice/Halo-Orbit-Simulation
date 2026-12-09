add_executable(halo_tests
  test_smoke.cpp
  test_units.cpp
  test_dual.cpp
  test_kerr_newman.cpp
  test_spacetime_generic.cpp
  test_integrators.cpp)
target_link_libraries(halo_tests PRIVATE halo Catch2::Catch2WithMain)

include(CTest)
include(Catch)
catch_discover_tests(halo_tests)
