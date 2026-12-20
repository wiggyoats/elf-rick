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
option(LFRIC_R_SOLVER_PRECISION_64 "64-bit solver precision (LFRic R_SOLVER_PRECISION=64, its rsolver64 builds)" OFF)
set(LFRIC_MAX_COLUMN_LAYERS "" CACHE STRING "Longest column (layers) of the kernels with per-thread column arrays; empty: 512, or 128 on a CUDA build")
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

# --- NetCDF (C API) and, optionally, XIOS -------------------------------------
# With XIOS the port writes LFRic's UGRID diagnostics through the same XIOS
# library and XML as the Fortran. XIOS writes one file from many processes,
# so it needs the MPI build of NetCDF; the port then uses that build for
# reading meshes too (same C API).
set(LFRIC_XIOS_DIR "" CACHE PATH "An XIOS build (with inc/ and lib/libxios.a), or empty for no file output")
set(LFRIC_NETCDF_MPI_DIR "/usr/lib/x86_64-linux-gnu/netcdf/mpi" CACHE PATH "The MPI build of NetCDF (for XIOS)")
set(LFRIC_HDF5_MPI_DIR "/usr/lib/x86_64-linux-gnu/hdf5/openmpi" CACHE PATH "The MPI build of HDF5 (for XIOS)")
if(LFRIC_XIOS_DIR AND NOT EXISTS "${LFRIC_XIOS_DIR}/lib/libxios.a")
  message(STATUS "No XIOS at ${LFRIC_XIOS_DIR}: building without file output")
  set(LFRIC_XIOS_DIR "")
endif()
find_package(PkgConfig REQUIRED)
if(LFRIC_XIOS_DIR)
  add_library(lfric_netcdf INTERFACE)
  target_include_directories(lfric_netcdf INTERFACE "${LFRIC_NETCDF_MPI_DIR}/include")
  target_link_directories(lfric_netcdf INTERFACE "${LFRIC_NETCDF_MPI_DIR}" "${LFRIC_HDF5_MPI_DIR}")
  target_link_libraries(lfric_netcdf INTERFACE "${LFRIC_XIOS_DIR}/lib/libxios.a" netcdf hdf5_hl hdf5 z stdc++ gfortran mpi_mpifh)
  target_link_options(lfric_netcdf INTERFACE "-Wl,-rpath,${LFRIC_NETCDF_MPI_DIR}" "-Wl,-rpath,${LFRIC_HDF5_MPI_DIR}")
  set(LFRIC_IO_SOURCE src/io/xios_output.cpp)
  message(STATUS "XIOS file output: ${LFRIC_XIOS_DIR}")
else()
  pkg_check_modules(NETCDF REQUIRED IMPORTED_TARGET netcdf)
  add_library(lfric_netcdf INTERFACE)
  target_link_libraries(lfric_netcdf INTERFACE PkgConfig::NETCDF)
  set(LFRIC_IO_SOURCE src/io/output_none.cpp)
endif()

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
  src/driver/coordinates.cpp
  src/io/input.cpp
  ${LFRIC_IO_SOURCE})
target_include_directories(lfric PUBLIC src)
target_link_libraries(lfric PUBLIC Kokkos::kokkos MPI::MPI_CXX lfric_netcdf)
target_compile_options(lfric PUBLIC -Wall -Wextra)
if(LFRIC_STRICT_FP)
  target_compile_options(lfric PUBLIC -ffp-contract=off)
endif()
if(LFRIC_PLAIN_MATMUL)
  target_compile_definitions(lfric PUBLIC LFRIC_PLAIN_MATMUL)
endif()
if(LFRIC_MAX_COLUMN_LAYERS)
  target_compile_definitions(lfric PUBLIC LFRIC_MAX_COLUMN_LAYERS=${LFRIC_MAX_COLUMN_LAYERS})
endif()
if(LFRIC_R_SOLVER_PRECISION_64)
  target_compile_definitions(lfric PUBLIC LFRIC_R_SOLVER_PRECISION_64)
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
  src/apps/gungho_model/semi_implicit.cpp
  src/apps/gungho_model/tracer_transport.cpp
  src/apps/gungho_model/physics.cpp
  src/apps/gungho_model/leonard.cpp
  src/apps/gungho_model/smagorinsky.cpp
  src/apps/gungho_model/column_physics.cpp
  src/apps/gungho_model/lam.cpp
  src/apps/gungho_model/conservation.cpp
  src/apps/gungho_model/energy_correction.cpp
  src/apps/gungho_model/momentum.cpp
  src/apps/gungho_model/atm_fields.cpp
  src/apps/gungho_model/atm_physics.cpp
  src/apps/gungho_model/stochastic_physics.cpp
  src/apps/gungho_model/start_dump.cpp
  src/apps/gungho_model/ancil.cpp
  src/apps/gungho_model/ancil_fill.cpp
  src/apps/gungho_model/time_axis.cpp
  src/apps/gungho_model/lbc_file.cpp
  src/apps/gungho_model/nudging.cpp
  src/apps/gungho_model/iau.cpp
  src/apps/gungho_model/checkpoint.cpp
  src/apps/gungho_model/diagnostics.cpp)
target_link_libraries(gungho_model PRIVATE lfric)

# lfric_atm physics (src/physics): ported UM, JULES and interface kernels, each
# checked against calls captured from the Fortran (tests/kcap_main.cpp). An
# object library, so every kernel's test runner registration is linked in.
file(GLOB_RECURSE LFRIC_PHYSICS_SOURCES CONFIGURE_DEPENDS ${CMAKE_SOURCE_DIR}/src/physics/*.cpp)
# Kernels still being ported (tested on their own with tools/kcap_check.sh) can
# be left out of the build with this regex. Currently empty (CoMorph's generated
# code compiles and passes its captures since 2026-12-06).
set(LFRIC_PHYSICS_EXCLUDE "" CACHE STRING "Regular expression of physics sources not yet in the build" FORCE)
if(LFRIC_PHYSICS_EXCLUDE)
  list(FILTER LFRIC_PHYSICS_SOURCES EXCLUDE REGEX "${LFRIC_PHYSICS_EXCLUDE}")
  list(APPEND LFRIC_PHYSICS_SOURCES ${CMAKE_SOURCE_DIR}/src/physics/socrates/spectral_bands.cpp)
  list(REMOVE_DUPLICATES LFRIC_PHYSICS_SOURCES)
endif()
add_library(lfric_physics OBJECT ${LFRIC_PHYSICS_SOURCES})
target_link_libraries(lfric_physics PUBLIC lfric)
target_sources(gungho_model PRIVATE $<TARGET_OBJECTS:lfric_physics>)

if(LFRIC_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
