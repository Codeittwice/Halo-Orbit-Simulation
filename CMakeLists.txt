cmake_minimum_required(VERSION 3.20)
project(halo_kn VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# ---------------------------------------------------------------------------
# Dependencies: FetchContent only (PLAN section 2).
# ---------------------------------------------------------------------------
include(FetchContent)
set(FETCHCONTENT_QUIET OFF)

# Eigen 3.4: header-only. SOURCE_SUBDIR points at a folder without a
# CMakeLists.txt so Eigen's own build (tests, docs) is never configured.
FetchContent_Declare(eigen
  URL https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz
  SOURCE_SUBDIR does_not_exist
  DOWNLOAD_EXTRACT_TIMESTAMP TRUE)

FetchContent_Declare(json
  URL https://github.com/nlohmann/json/releases/download/v3.11.3/json.tar.xz
  DOWNLOAD_EXTRACT_TIMESTAMP TRUE)

FetchContent_Declare(catch2
  URL https://github.com/catchorg/Catch2/archive/refs/tags/v3.5.4.tar.gz
  DOWNLOAD_EXTRACT_TIMESTAMP TRUE)

FetchContent_MakeAvailable(eigen json catch2)
list(APPEND CMAKE_MODULE_PATH ${catch2_SOURCE_DIR}/extras)  # for catch_discover_tests

# ---------------------------------------------------------------------------
# The header-only library target. Everything under include/halo is a header.
# ---------------------------------------------------------------------------
add_library(halo INTERFACE)
target_include_directories(halo INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/include)
# SYSTEM: keeps third-party warnings (Eigen 3.4 + new MSVC: C5054) out of our output.
target_include_directories(halo SYSTEM INTERFACE ${eigen_SOURCE_DIR})
target_link_libraries(halo INTERFACE nlohmann_json::nlohmann_json)
target_compile_features(halo INTERFACE cxx_std_20)

if(MSVC)
  target_compile_options(halo INTERFACE /W4 /permissive- /utf-8)
else()
  target_compile_options(halo INTERFACE -Wall -Wextra -Wpedantic)
endif()

# OpenMP is optional; only the scans (M8) use it.
find_package(OpenMP QUIET)
if(OpenMP_CXX_FOUND)
  message(STATUS "OpenMP found: scans can run in parallel")
else()
  message(STATUS "OpenMP not found: scans will run serially")
endif()

# Git commit stored in every output's JSON sidecar (PLAN section 2b).
execute_process(COMMAND git rev-parse --short HEAD
  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
  OUTPUT_VARIABLE HALO_GIT_HASH OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
if(NOT HALO_GIT_HASH)
  set(HALO_GIT_HASH "unknown")
endif()

enable_testing()
add_subdirectory(tests)

# apps/ is added when the first app exists (M3).
if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/apps/CMakeLists.txt)
  add_subdirectory(apps)
endif()

# ---------------------------------------------------------------------------
# Native research GUI (halo_gui): Dear ImGui + ImPlot + GLFW, fetched like the other dependencies.
# Turn off with -DHALO_BUILD_GUI=OFF (the physics core and all tests never depend on it).
# ---------------------------------------------------------------------------
option(HALO_BUILD_GUI "Build the halo_gui research application" ON)
if(HALO_BUILD_GUI)
  add_subdirectory(gui)
endif()
