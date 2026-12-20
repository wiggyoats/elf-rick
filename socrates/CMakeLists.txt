cmake_minimum_required(VERSION 3.25)
project(lfric_socrates VERSION 0.1.0 LANGUAGES CXX
        DESCRIPTION "SOCRATES (radiative transfer) in C++/Kokkos, for LFRic")

# An object library, lfric_socrates, of the sources in socrates/ (an object library like the rest of the physics, so the
# programs link every object and no static registration is dropped). It depends only on lfric_core: what it needs from the model
# that hosts it is declared in socrates/host/ (if any) and defined by that model (lfric_apps).
#
# Built as part of lfric_apps, which adds this directory; on its own (a compile check), it adds lfric_core from
# LFRIC_CORE_DIR, by default a sibling checkout (../lfric_core, or ../elf-rick-core).
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

if(NOT TARGET lfric)
  set(lfric_core_default "${CMAKE_CURRENT_SOURCE_DIR}/../lfric_core")
  if(NOT EXISTS "${lfric_core_default}/CMakeLists.txt" AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../elf-rick-core/CMakeLists.txt")
    set(lfric_core_default "${CMAKE_CURRENT_SOURCE_DIR}/../elf-rick-core")
  endif()
  set(LFRIC_CORE_DIR "${lfric_core_default}" CACHE PATH "lfric_core checkout")
  add_subdirectory("${LFRIC_CORE_DIR}" lfric_core)
endif()

file(GLOB_RECURSE lfric_socrates_sources CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/socrates/*.cpp")
add_library(lfric_socrates OBJECT ${lfric_socrates_sources})
target_include_directories(lfric_socrates PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")
target_link_libraries(lfric_socrates PUBLIC lfric)
