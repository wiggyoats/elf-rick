cmake_minimum_required(VERSION 3.25)
project(lfric_apps VERSION 0.1.0 LANGUAGES CXX
        DESCRIPTION "LFRic applications in C++/Kokkos: gungho_model (lfric_atm), gravity_wave, the UM physics")

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

option(LFRIC_BUILD_TESTS "Build unit and regression tests" ON)
set(LFRIC_REFERENCE_DIR "" CACHE PATH "Directory with the Fortran reference run (for the regression test)")

# --- The other repositories (dependencies.yaml) --------------------------------
# lfric_core and the physics libraries, each a checkout of the commit dependencies.yaml pins. By default they sit
# beside this one, named as in the Fortran (../lfric_core, ../jules, ...) or as their repositories (../elf-rick-core,
# ../elf-rick-jules, ...); tools/fetch_dependencies.py clones them so. Set LFRIC_<NAME>_DIR to use another checkout.
function(lfric_dependency var name repo)
  set(dir "${CMAKE_CURRENT_SOURCE_DIR}/../${name}")
  if(NOT EXISTS "${dir}/CMakeLists.txt" AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../${repo}/CMakeLists.txt")
    set(dir "${CMAKE_CURRENT_SOURCE_DIR}/../${repo}")
  endif()
  set(${var} "${dir}" CACHE PATH "${name} checkout (see dependencies.yaml)")
  if(NOT EXISTS "${${var}}/CMakeLists.txt")
    message(FATAL_ERROR "No ${name} at ${${var}}: run tools/fetch_dependencies.py, or set ${var}")
  endif()
  message(STATUS "${name}: ${${var}}")
endfunction()
lfric_dependency(LFRIC_CORE_DIR lfric_core elf-rick-core)
lfric_dependency(LFRIC_JULES_DIR jules elf-rick-jules)
lfric_dependency(LFRIC_SOCRATES_DIR socrates elf-rick-socrates)
lfric_dependency(LFRIC_UKCA_DIR ukca elf-rick-ukca)
lfric_dependency(LFRIC_CASIM_DIR casim elf-rick-casim)
add_subdirectory("${LFRIC_CORE_DIR}" lfric_core)
add_subdirectory("${LFRIC_JULES_DIR}" jules)
add_subdirectory("${LFRIC_SOCRATES_DIR}" socrates)
add_subdirectory("${LFRIC_UKCA_DIR}" ukca)
add_subdirectory("${LFRIC_CASIM_DIR}" casim)
include(FetchContent)
find_package(MPI REQUIRED COMPONENTS CXX)

# --- Applications -------------------------------------------------------------
add_executable(gravity_wave
  applications/gravity_wave/main.cpp
  applications/gravity_wave/gravity_wave.cpp)
target_link_libraries(gravity_wave PRIVATE lfric)
target_include_directories(gravity_wave PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})

add_executable(gungho_model
  applications/gungho_model/main.cpp
  applications/gungho_model/gungho_model.cpp
  applications/gungho_model/transport.cpp
  applications/gungho_model/ffsl.cpp
  applications/gungho_model/si_operators.cpp
  applications/gungho_model/semi_implicit.cpp
  applications/gungho_model/tracer_transport.cpp
  applications/gungho_model/physics.cpp
  applications/gungho_model/leonard.cpp
  applications/gungho_model/smagorinsky.cpp
  applications/gungho_model/column_physics.cpp
  applications/gungho_model/lam.cpp
  applications/gungho_model/conservation.cpp
  applications/gungho_model/energy_correction.cpp
  applications/gungho_model/momentum.cpp
  applications/gungho_model/atm_fields.cpp
  applications/gungho_model/atm_physics.cpp
  applications/gungho_model/coarse_aerosol.cpp
  applications/gungho_model/aerosol_diags.cpp
  applications/gungho_model/made_diags.cpp
  applications/gungho_model/pmsl.cpp
  applications/gungho_model/plev_diags.cpp
  applications/gungho_model/vorticity_diags.cpp
  applications/gungho_model/diagnostic_requests.cpp
  applications/gungho_model/stochastic_physics.cpp
  applications/gungho_model/start_dump.cpp
  applications/gungho_model/ancil.cpp
  applications/gungho_model/ancil_fill.cpp
  applications/gungho_model/time_axis.cpp
  applications/gungho_model/lbc_file.cpp
  applications/gungho_model/nudging.cpp
  applications/gungho_model/iau.cpp
  applications/gungho_model/checkpoint.cpp
  applications/gungho_model/diagnostics.cpp)
target_link_libraries(gungho_model PRIVATE lfric)
target_include_directories(gungho_model PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})

# lfric_atm physics: the UM's schemes (science/physics_schemes: um, comorph, hoc, stph, f2c) and the interfaces
# between LFRic and the physics (interfaces/: the kernels and the glue to JULES, SOCRATES, UKCA and CASIM), each
# kernel checked against calls captured from the Fortran (tests/kcap_main.cpp). An object library, as are the
# physics libraries and lfric_core's support library, so every kernel's test runner registration is linked in.
file(GLOB_RECURSE LFRIC_PHYSICS_SOURCES CONFIGURE_DEPENDS
  ${CMAKE_CURRENT_SOURCE_DIR}/science/physics_schemes/*.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/interfaces/*.cpp)
add_library(lfric_physics OBJECT ${LFRIC_PHYSICS_SOURCES})
target_include_directories(lfric_physics PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(lfric_physics PUBLIC lfric lfric_support lfric_jules lfric_socrates lfric_ukca lfric_casim)
# Every object of the physics, for the programs that run it (gungho_model, tests/kcap_tests).
set(LFRIC_PHYSICS_OBJECTS
  $<TARGET_OBJECTS:lfric_physics> $<TARGET_OBJECTS:lfric_support> $<TARGET_OBJECTS:lfric_jules>
  $<TARGET_OBJECTS:lfric_socrates> $<TARGET_OBJECTS:lfric_ukca> $<TARGET_OBJECTS:lfric_casim>)
target_sources(gungho_model PRIVATE ${LFRIC_PHYSICS_OBJECTS})
target_link_libraries(gungho_model PRIVATE lfric_physics)

if(LFRIC_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
