cmake_minimum_required(VERSION 3.25)
project(lfric_core VERSION 0.1.0 LANGUAGES CXX
        DESCRIPTION "LFRic core in C++/Kokkos: infrastructure, components, simple_diffusion and the port's support library")

# Built on its own, or as a subproject of lfric_apps or of a physics library (add_subdirectory), which then use the
# targets: lfric (the library), lfric_support (the port's support code, an object library) and simple_diffusion.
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
set(LFRIC_MAX_COLUMN_LAYERS "" CACHE STRING "Longest column (layers) of the kernels with per-thread column arrays; empty: 512, or 128 on a CUDA build without LFRIC_DYNAMIC_COLUMN_SCRATCH")
option(LFRIC_COLUMN_SCRATCH_CHECK "Check every index into those arrays (with LFRIC_DYNAMIC_COLUMN_SCRATCH; slow)" OFF)

include(FetchContent)
# Imported targets (MPI, NetCDF, a system Kokkos) visible to the projects that add this one as a subdirectory.
set(CMAKE_FIND_PACKAGE_TARGETS_GLOBAL ON)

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

# On by default in a CUDA build, unless LFRIC_MAX_COLUMN_LAYERS asks for arrays of a fixed length.
set(lfric_column_scratch_default OFF)
if((Kokkos_ENABLE_CUDA OR "CUDA" IN_LIST Kokkos_DEVICES) AND NOT LFRIC_MAX_COLUMN_LAYERS)
  set(lfric_column_scratch_default ON)
endif()
option(LFRIC_DYNAMIC_COLUMN_SCRATCH "Size those kernels' column arrays at run time, from a device memory pool on a CUDA build (infrastructure/column_scratch.hpp)" ${lfric_column_scratch_default})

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
  set(LFRIC_IO_SOURCE components/lfric-xios/xios_output.cpp)
  message(STATUS "XIOS file output: ${LFRIC_XIOS_DIR}")
else()
  pkg_check_modules(NETCDF REQUIRED IMPORTED_TARGET GLOBAL netcdf)
  add_library(lfric_netcdf INTERFACE)
  target_link_libraries(lfric_netcdf INTERFACE PkgConfig::NETCDF)
  set(LFRIC_IO_SOURCE components/lfric-xios/output_none.cpp)
endif()

# --- Library ------------------------------------------------------------------
add_library(lfric
  infrastructure/namelist.cpp
  infrastructure/config.cpp
  infrastructure/global_mesh.cpp
  infrastructure/mesh.cpp
  infrastructure/function_space.cpp
  infrastructure/halo_exchange.cpp
  components/science/algorithms.cpp
  components/science/fem_constants.cpp
  components/driver/coordinates.cpp
  components/lfric-xios/input.cpp
  ${LFRIC_IO_SOURCE})
target_include_directories(lfric PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_features(lfric PUBLIC cxx_std_20)
target_link_libraries(lfric PUBLIC Kokkos::kokkos MPI::MPI_CXX lfric_netcdf)
target_compile_options(lfric PUBLIC -Wall -Wextra)
# CUDA (nvcc through Kokkos's nvcc_wrapper): without --fmad=false nvcc fuses multiply-adds and the results
# differ from the CPU's in the last bits; the port's constexpr helpers are called from device code, which
# needs --expt-relaxed-constexpr. Added here so a CUDA build cannot leave them out; flags already given in
# CMAKE_CXX_FLAGS are not repeated.
if(Kokkos_ENABLE_CUDA OR "CUDA" IN_LIST Kokkos_DEVICES)
  foreach(flag --fmad=false --expt-relaxed-constexpr)
    string(FIND " ${CMAKE_CXX_FLAGS} " " ${flag} " given)
    if(given EQUAL -1)
      target_compile_options(lfric PUBLIC ${flag})
    endif()
  endforeach()
endif()
if(LFRIC_STRICT_FP)
  target_compile_options(lfric PUBLIC -ffp-contract=off)
endif()
if(LFRIC_PLAIN_MATMUL)
  target_compile_definitions(lfric PUBLIC LFRIC_PLAIN_MATMUL)
endif()
if(LFRIC_DYNAMIC_COLUMN_SCRATCH)
  target_compile_definitions(lfric PUBLIC LFRIC_DYNAMIC_COLUMN_SCRATCH)
  if(LFRIC_COLUMN_SCRATCH_CHECK)
    target_compile_definitions(lfric PUBLIC LFRIC_COLUMN_SCRATCH_CHECK)
  endif()
  if(LFRIC_MAX_COLUMN_LAYERS)
    message(WARNING "LFRIC_MAX_COLUMN_LAYERS has no effect with LFRIC_DYNAMIC_COLUMN_SCRATCH")
  endif()
elseif(LFRIC_MAX_COLUMN_LAYERS)
  target_compile_definitions(lfric PUBLIC LFRIC_MAX_COLUMN_LAYERS=${LFRIC_MAX_COLUMN_LAYERS})
endif()
if(LFRIC_R_SOLVER_PRECISION_64)
  target_compile_definitions(lfric PUBLIC LFRIC_R_SOLVER_PRECISION_64)
endif()

add_executable(simple_diffusion
  applications/simple_diffusion/main.cpp
  applications/simple_diffusion/simple_diffusion.cpp)
target_link_libraries(simple_diffusion PRIVATE lfric)

# --- Support -------------------------------------------------------------------
# What every part of the port shares beyond LFRic's own infrastructure (support/): the ported glibc libm and
# gfortran runtime routines, the Fortran array and intrinsic helpers, the allocators, and the harness that checks
# kernels against calls captured from the Fortran (kcap). The headers come with lfric's include directory; the two
# sources are an object library so that the programs that use them link every object.
add_library(lfric_support OBJECT support/kcap.cpp support/device_physics.cpp support/resident.cpp)
target_link_libraries(lfric_support PUBLIC lfric)
