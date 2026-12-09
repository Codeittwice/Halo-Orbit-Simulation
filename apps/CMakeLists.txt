# One executable per app. HALO_GIT_HASH is set in the root CMakeLists.txt.
add_executable(inspect inspect.cpp)
target_link_libraries(inspect PRIVATE halo)
target_compile_definitions(inspect PRIVATE HALO_GIT_HASH="${HALO_GIT_HASH}")

add_executable(dual_trace dual_trace.cpp)
target_link_libraries(dual_trace PRIVATE halo)

add_executable(orbit orbit.cpp)
target_link_libraries(orbit PRIVATE halo)
target_compile_definitions(orbit PRIVATE HALO_GIT_HASH="${HALO_GIT_HASH}")

# `cmake --install build-release` copies the executables and example configs to dist/
# (a self-contained folder: no compiler or dependencies needed to run them).
install(TARGETS inspect orbit dual_trace RUNTIME DESTINATION bin)
install(DIRECTORY ${CMAKE_SOURCE_DIR}/configs/ DESTINATION configs)
install(DIRECTORY ${CMAKE_SOURCE_DIR}/python/ DESTINATION python FILES_MATCHING PATTERN "*.py")

add_executable(potential_map potential_map.cpp)
target_link_libraries(potential_map PRIVATE halo)
target_compile_definitions(potential_map PRIVATE HALO_GIT_HASH="${HALO_GIT_HASH}")
install(TARGETS potential_map RUNTIME DESTINATION bin)

add_executable(halo_find halo.cpp)
set_target_properties(halo_find PROPERTIES OUTPUT_NAME halo)
target_link_libraries(halo_find PRIVATE halo)
target_compile_definitions(halo_find PRIVATE HALO_GIT_HASH="${HALO_GIT_HASH}")
install(TARGETS halo_find RUNTIME DESTINATION bin)

add_executable(balance_map balance_map.cpp)
target_link_libraries(balance_map PRIVATE halo)
target_compile_definitions(balance_map PRIVATE HALO_GIT_HASH="${HALO_GIT_HASH}")
install(TARGETS balance_map RUNTIME DESTINATION bin)

add_executable(scan scan.cpp)
target_link_libraries(scan PRIVATE halo)
if(OpenMP_CXX_FOUND)
  target_link_libraries(scan PRIVATE OpenMP::OpenMP_CXX)
endif()
target_compile_definitions(scan PRIVATE HALO_GIT_HASH="${HALO_GIT_HASH}")
install(TARGETS scan RUNTIME DESTINATION bin)
