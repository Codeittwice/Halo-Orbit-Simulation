# One executable per app. HALO_GIT_HASH is set in the root CMakeLists.txt.
add_executable(inspect inspect.cpp)
target_link_libraries(inspect PRIVATE halo)
target_compile_definitions(inspect PRIVATE HALO_GIT_HASH="${HALO_GIT_HASH}")
