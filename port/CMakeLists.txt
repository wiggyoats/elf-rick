cmake_minimum_required(VERSION 3.25)
project(lfric_kokkos_pilot VERSION 0.1.0 LANGUAGES CXX
        DESCRIPTION "Pilot port of LFRic infrastructure + simple_diffusion to C++/Kokkos")

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

option(LFRIC_STRICT_FP "Disable FP contraction so results can match the Fortran bit for bit" ON)
option(LFRIC_PLAIN_MATMUL "Round products and sums separately in matrix products (gfortran's MATMUL on CPUs without FMA)" OFF)
option(LFRIC_BUILD_TESTS "Build unit and regression tests" ON)
set(LFRIC_REFERENCE_DIR "" CACHE PATH "Directory with the Fortran reference run (for the regression test)")

include(FetchContent)

# --- Kokkos -----------------------------------------------------------------
find_package(Kokkos 4.5 QUIET)
if(NOT Kokkos_FOUND)
  message(STATUS "Kokkos not found on the system: fetching 5.3.0")
  set(Kokkos_ENABLE_SERIAL ON CACHE BOOL "")
  set(Kokkos_ENABLE_OPENMP ON CACHE BOOL "")
  FetchContent_Declare(Kokkos
    URL https://github.com/kokkos/kokkos/releases/download/5.3.0/kokkos-5.3.0.tar.gz
    URL_HASH SHA256=f1875cacec93d4d4cbd6f391a38994abb67ccffea5ecee2b4be7a8191941ef88
    DOWNLOAD_EXTRACT_TIMESTAMP ON)
  FetchContent_MakeAvailable(Kokkos)
endif()

# --- MPI ----------------------------------------------------------------------
find_package(MPI REQUIRED COMPONENTS CXX)

# --- NetCDF (C API) -----------------------------------------------------------
find_package(PkgConfig REQUIRED)
pkg_check_modules(NETCDF REQUIRED IMPORTED_TARGET netcdf)

# --- Library ------------------------------------------------------------------
add_library(lfric
  src/infrastructure/namelist.cpp
  src/infrastructure/config.cpp
  src/infrastructure/global_mesh.cpp
  src/infrastructure/mesh.cpp
  src/infrastructure/function_space.cpp
  src/infrastructure/halo_exchange.cpp
  src/science/algorithms.cpp
  src/science/fem_constants.cpp
  src/driver/coordinates.cpp)
target_include_directories(lfric PUBLIC src)
target_link_libraries(lfric PUBLIC Kokkos::kokkos MPI::MPI_CXX PkgConfig::NETCDF)
target_compile_options(lfric PUBLIC -Wall -Wextra)
if(LFRIC_STRICT_FP)
  target_compile_options(lfric PUBLIC -ffp-contract=off)
endif()
if(LFRIC_PLAIN_MATMUL)
  target_compile_definitions(lfric PUBLIC LFRIC_PLAIN_MATMUL)
endif()

add_executable(simple_diffusion
  src/apps/simple_diffusion/main.cpp
  src/apps/simple_diffusion/simple_diffusion.cpp)
target_link_libraries(simple_diffusion PRIVATE lfric)

add_executable(gravity_wave
  src/apps/gravity_wave/main.cpp
  src/apps/gravity_wave/gravity_wave.cpp)
target_link_libraries(gravity_wave PRIVATE lfric)

add_executable(gungho_model
  src/apps/gungho_model/main.cpp
  src/apps/gungho_model/gungho_model.cpp
  src/apps/gungho_model/transport.cpp
  src/apps/gungho_model/ffsl.cpp
  src/apps/gungho_model/si_operators.cpp
  src/apps/gungho_model/semi_implicit.cpp)
target_link_libraries(gungho_model PRIVATE lfric)

if(LFRIC_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
