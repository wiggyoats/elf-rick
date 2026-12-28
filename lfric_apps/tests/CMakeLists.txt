find_package(Catch2 3 QUIET)
if(NOT Catch2_FOUND)
  message(STATUS "Catch2 not found on the system: fetching 3.8.1")
  FetchContent_Declare(Catch2
    URL https://github.com/catchorg/Catch2/archive/refs/tags/v3.8.1.tar.gz
    URL_HASH SHA256=18b3f70ac80fccc340d8c6ff0f339b2ae64944782f8d2fca2bd705cf47cadb79
    DOWNLOAD_EXTRACT_TIMESTAMP ON)
  FetchContent_MakeAvailable(Catch2)
  list(APPEND CMAKE_MODULE_PATH ${catch2_SOURCE_DIR}/extras)
endif()
include(Catch)

# Memory. ctest -j N starts tests until N processors are in use (PROCESSORS); the regression tests also take
# memory from a budget, LFRIC_TEST_MEMORY_GB (half the machine's memory by default), in 100 MB slots of the
# resource "mem": each needs its peak recorded in test_memory.txt (tests/record_test_memory.py writes it from a
# suite's runs) and a quarter more, or LFRIC_TEST_MEMORY_DEFAULT_MB if it has none. So heavy tests wait for each
# other instead of running together. Each run is also capped at the whole budget (a systemd scope), so one
# that runs away is stopped instead of the out-of-memory killer taking the desktop.
cmake_host_system_information(RESULT lfric_total_mb QUERY TOTAL_PHYSICAL_MEMORY)
math(EXPR lfric_half_gb "${lfric_total_mb} / 2048")
set(LFRIC_TEST_MEMORY_GB "${lfric_half_gb}" CACHE STRING "Memory the tests that run at once may take together (GB)")
set(LFRIC_TEST_MEMORY_DEFAULT_MB 1000 CACHE STRING "Memory assumed for a regression test with no recorded peak (MB)")
math(EXPR lfric_mem_slots "${LFRIC_TEST_MEMORY_GB} * 10")
math(EXPR lfric_memory_cap_mb "${LFRIC_TEST_MEMORY_GB} * 1024")
file(WRITE "${CMAKE_BINARY_DIR}/test_resources.json"
  "{\"version\": {\"major\": 1, \"minor\": 0},\n \"local\": [{\"mem\": [{\"id\": \"0\", \"slots\": ${lfric_mem_slots}}]}]}\n")
set(CTEST_RESOURCE_SPEC_FILE "${CMAKE_BINARY_DIR}/test_resources.json" CACHE FILEPATH "ctest's resource spec" FORCE)
find_program(LFRIC_SYSTEMD_RUN systemd-run)
find_program(LFRIC_GNU_TIME time PATHS /usr/bin NO_DEFAULT_PATH)
set(lfric_test_memory_file "${CMAKE_CURRENT_SOURCE_DIR}/test_memory.txt")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${lfric_test_memory_file}")
set(lfric_test_memory "")
if(EXISTS "${lfric_test_memory_file}")
  file(STRINGS "${lfric_test_memory_file}" lfric_test_memory REGEX "^[A-Za-z0-9_]+ [0-9]+$")
endif()
# The test's memory slots: its recorded peak and a quarter, at most the whole budget.
function(lfric_test_memory test)
  set(mb "${LFRIC_TEST_MEMORY_DEFAULT_MB}")
  foreach(line IN LISTS lfric_test_memory)
    if(line MATCHES "^${test} ([0-9]+)$")
      set(mb "${CMAKE_MATCH_1}")
    endif()
  endforeach()
  math(EXPR slots "(${mb} * 5 / 4 + 99) / 100")
  if(slots GREATER lfric_mem_slots)
    set(slots ${lfric_mem_slots})
  endif()
  set_tests_properties(${test} PROPERTIES RESOURCE_GROUPS "mem:${slots}")
endfunction()

set(LFRIC_TEST_MESH "${PROJECT_SOURCE_DIR}/reference/run-kgo/mesh_C24.nc"
    CACHE FILEPATH "C24 cubed-sphere UGRID mesh used by the unit tests")

add_executable(unit_tests
  main.cpp
  test_utilities.cpp
  test_function_space.cpp
  test_partition.cpp
  test_coordinates.cpp
  test_kernels.cpp
  test_invoke.cpp
  test_solvers.cpp
  test_ffsl.cpp)
target_link_libraries(unit_tests PRIVATE lfric Catch2::Catch2)
target_include_directories(unit_tests PRIVATE ${PROJECT_SOURCE_DIR})
target_compile_definitions(unit_tests PRIVATE LFRIC_TEST_MESH="${LFRIC_TEST_MESH}")
catch_discover_tests(unit_tests PROPERTIES ENVIRONMENT "OMP_PROC_BIND=false")

# Tests that need several MPI processes.
add_executable(mpi_tests mpi_main.cpp test_halo_exchange.cpp test_invoke.cpp)
target_link_libraries(mpi_tests PRIVATE lfric Catch2::Catch2)
target_include_directories(mpi_tests PRIVATE ${PROJECT_SOURCE_DIR})
target_compile_definitions(mpi_tests PRIVATE LFRIC_TEST_MESH="${LFRIC_TEST_MESH}")
foreach(ranks IN ITEMS 1 2 6)
  add_test(NAME mpi_tests_${ranks}_ranks
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} $<TARGET_FILE:mpi_tests>)
  set_tests_properties(mpi_tests_${ranks}_ranks PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=1;OMP_PROC_BIND=false" PROCESSORS ${ranks})
endforeach()

# Regression tests: run the port on a configuration and require output
# identical to the Fortran reference run of the same configuration on the
# same number of MPI processes. Each case is
# "program|name|reference run directory|ranks|threads|flag"; the directories
# sit beside LFRIC_REFERENCE_DIR.
find_package(Python3 COMPONENTS Interpreter)
if(LFRIC_REFERENCE_DIR AND EXISTS "${LFRIC_REFERENCE_DIR}/simple_diffusion-checksums.txt" AND Python3_FOUND)
  get_filename_component(reference_root "${LFRIC_REFERENCE_DIR}" DIRECTORY)
  get_filename_component(reference_name "${LFRIC_REFERENCE_DIR}" NAME)
  set(lfric_have_xios OFF)
  if(LFRIC_XIOS_DIR AND EXISTS "${LFRIC_XIOS_DIR}/lib/libxios.a")  # (as lfric_core decides)
    set(lfric_have_xios ON)
  endif()
  foreach(case IN ITEMS
      # Met Office regression configuration: Cartesian coordinates
      "simple_diffusion|reference_order|${reference_name}|1|1|--reference-order"
      "simple_diffusion|coloured_1_thread|${reference_name}|1|1|"
      "simple_diffusion|coloured_8_threads|${reference_name}|1|8|"
      "simple_diffusion|mpi_2_ranks|${reference_name}-mpi2|2|1|--reference-order"
      "simple_diffusion|mpi_6_ranks|${reference_name}-mpi6|6|1|--reference-order"
      "simple_diffusion|mpi_6_ranks_2_threads|${reference_name}-mpi6|6|2|"
      # Native cubed-sphere coordinates, on a freshly generated mesh
      "simple_diffusion|native_wtheta|run-native-wtheta|1|1|--reference-order"
      "simple_diffusion|native_wchi_8_threads|run-native-wchi|1|8|"
      "simple_diffusion|native_mpi_6_ranks|run-native-wtheta-mpi6|6|1|--reference-order"
      # The mesh file shipped with the app, which LFRic reads as stretched
      "simple_diffusion|native_shipped_mesh|run-native-oldmesh|1|1|--reference-order"
      # gravity_wave: Met Office default-C24 with a diagonal pressure preconditioner
      "gravity_wave|gw_diagonal|gw-t1-diag-4|1|1|--reference-order"
      "gravity_wave|gw_diagonal_mpi_2_ranks|gw-t1-diag-4-mpi2|2|1|--reference-order"
      "gravity_wave|gw_diagonal_mpi_6_ranks|gw-t1-diag-4-mpi6|6|1|--reference-order"
      "gravity_wave|gw_diagonal_36_steps_mpi_6_ranks|gw-t1-diag-36-mpi6|6|1|--reference-order"
      # gravity_wave: Met Office default-C24 as shipped (tridiagonal preconditioner)
      "gravity_wave|gw_tridiagonal|gw-t2-tri-4|1|1|--reference-order"
      "gravity_wave|gw_tridiagonal_native|gw-t2-tri-4-native|1|1|--reference-order"
      "gravity_wave|gw_tridiagonal_mpi_2_ranks|gw-t2-tri-4-mpi2|2|1|--reference-order"
      "gravity_wave|gw_tridiagonal_mpi_6_ranks|gw-t2-tri-4-mpi6|6|1|--reference-order"
      "gravity_wave|gw_default_c24_36_steps_mpi_6_ranks|gw-t2-tri-36-mpi6|6|1|--reference-order"
      # gravity_wave with multigrid: one- and two-level hierarchies, the
      # shipped four-level example, and the Met Office multigrid-C24_MG test
      "gravity_wave|gw_multigrid_1_level|gw-mg-levels1|1|1|--reference-order"
      "gravity_wave|gw_multigrid_2_levels|gw-mg-levels2|1|1|--reference-order"
      "gravity_wave|gw_multigrid_example|gw-example|1|1|--reference-order"
      "gravity_wave|gw_multigrid_example_mpi_2_ranks|gw-example-mpi2|2|1|--reference-order"
      "gravity_wave|gw_multigrid_example_mpi_6_ranks|gw-example-mpi6|6|1|--reference-order"
      "gravity_wave|gw_multigrid_c24_mg_mpi_6_ranks|gw-mo-multigrid-c24-mpi6|6|1|--reference-order"
      # gungho_model: Met Office no-timestep-method-C12 (the initial state) and
      # runge-kutta-for-linear-C12 (30 explicit steps), and two short variants
      "gungho_model|gm_initial_state|gm-g0-notimestep|1|1|--reference-order"
      "gungho_model|gm_runge_kutta_1_step|gm-g1-rk-1step|1|1|--reference-order"
      "gungho_model|gm_runge_kutta_not_rotating|gm-bisect-norot|1|1|--reference-order"
      "gungho_model|gm_runge_kutta_30_steps|gm-g1-rk|1|1|--reference-order"
      "gungho_model|gm_runge_kutta_five_stage_transport|gm-g2a-rk-ssp5|1|1|--reference-order"
      "gungho_model|gm_semi_implicit_1_step_debug|gm-g2-si-debug|1|1|--reference-order"
      "gungho_model|gm_semi_implicit_3_steps|gm-g2-si|1|1|--reference-order"
      "gungho_model|gm_semi_implicit_tight_tolerances|gm-g2-si-tight|1|1|--reference-order"
      "gungho_model|gm_runge_kutta_1_step_mpi_6_ranks|gm-g1-rk-1step-mpi6|6|1|--reference-order"
      "gungho_model|gm_runge_kutta_30_steps_mpi_2_ranks|gm-g1-rk-mpi2|2|1|--reference-order"
      "gungho_model|gm_semi_implicit_mpi_2_ranks|gm-g2-si-mpi2|2|1|--reference-order"
      "gungho_model|gm_semi_implicit_mpi_3_ranks|gm-g2-si-mpi3|3|1|--reference-order"
      "gungho_model|gm_semi_implicit_mpi_6_ranks|gm-g2-si-mpi6|6|1|--reference-order"
      "gungho_model|gm_semi_implicit_tight_mpi_6_ranks|gm-g2-si-tight-mpi6|6|1|--reference-order"
      "gungho_model|gm_semi_implicit_8_threads|gm-g2-si|1|8|--reference-order"
      "gungho_model|gm_semi_implicit_mpi_6_ranks_2_threads|gm-g2-si-mpi6|6|2|--reference-order"
      "gungho_model|gm_orography_initial_state|gm-o0-notimestep|1|1|--reference-order"
      "gungho_model|gm_orography_runge_kutta_30_steps|gm-o1-rk|1|1|--reference-order"
      "gungho_model|gm_orography_semi_implicit|gm-o2-si|1|1|--reference-order"
      "gungho_model|gm_orography_smooth_stretching|gm-o2-si-smooth|1|1|--reference-order"
      "gungho_model|gm_orography_not_lagged|gm-o2-si-nolag|1|1|--reference-order"
      "gungho_model|gm_orography_runge_kutta_mpi_6_ranks|gm-o1-rk-mpi6|6|1|--reference-order"
      "gungho_model|gm_orography_semi_implicit_mpi_6_ranks_2_threads|gm-o2-si-mpi6|6|2|--reference-order"
      "gungho_model|gm_lapse_rate_wind_initial_state|gm-d0-notimestep|1|1|--reference-order"
      "gungho_model|gm_lapse_rate_wind_runge_kutta|gm-d1-rk|1|1|--reference-order"
      "gungho_model|gm_lapse_rate_wind_semi_implicit|gm-d2-si|1|1|--reference-order"
      "gungho_model|gm_lapse_rate_wind_semi_implicit_tight|gm-d2-si-tight|1|1|--reference-order"
      "gungho_model|gm_lapse_rate_wind_semi_implicit_mpi_6_ranks_2_threads|gm-d2-si-mpi6|6|2|--reference-order"
      "gungho_model|gm_multigrid_bicgstab|gm-m2-si|1|1|--reference-order"
      "gungho_model|gm_multigrid_preconditioner_only|gm-m2-si-preconly|1|1|--reference-order"
      "gungho_model|gm_multigrid_tight_tolerances|gm-m2-si-tight|1|1|--reference-order"
      "gungho_model|gm_multigrid_mountain_full_buoyancy|gm-dm2-si|1|1|--reference-order"
      "gungho_model|gm_multigrid_mountain_mpi_6_ranks_2_threads|gm-dm2-si-mpi6|6|2|--reference-order"
      "gungho_model|gm_ffsl_split_transport|gm-fa2-si|1|1|--reference-order"
      "gungho_model|gm_ffsl_split_transport_8_threads|gm-fa2-si|1|8|--reference-order"
      "gungho_model|gm_ffsl_split_transport_mpi_6_ranks_2_threads|gm-fa2-si-mpi6|6|2|--reference-order"
      "gungho_model|gm_ffsl_met_office_transport_settings|gm-fb2-si|1|1|--reference-order"
      "gungho_model|gm_ffsl_met_office_transport_settings_mpi_6_ranks_2_threads|gm-fb2-si-mpi6|6|2|--reference-order"
      "gungho_model|gm_dcmip200_c24_5_steps|gm-dcmip200-c24|1|1|--reference-order"
      "gungho_model|gm_dcmip200_c24_debug_log|gm-dcmip200-c24-debug|1|1|--reference-order"
      "gungho_model|gm_dcmip200_c24_mpi_6_ranks_2_threads|gm-dcmip200-c24-mpi6|6|2|--reference-order"
      "gungho_model|gm_xios_output|gm-io-si|1|1|--reference-order"
      "gungho_model|gm_xios_output_8_threads|gm-io-si|1|8|--reference-order"
      "gungho_model|gm_xios_output_mpi_6_ranks_2_threads|gm-io-si-mpi6|6|2|--reference-order"
      "gungho_model|gm_moist_baroclinic_initial_state|gm-mb0-notimestep|1|1|--reference-order"
      "gungho_model|gm_moist_baroclinic_semi_implicit|gm-mb1-si|1|1|--reference-order"
      "gungho_model|gm_moist_baroclinic_8_threads|gm-mb1-si|1|8|--reference-order"
      "gungho_model|gm_moist_baroclinic_mpi_6_ranks_2_threads|gm-mb1-si-mpi6|6|2|--reference-order"
      "gungho_model|gm_moist_dcmip_levels|gm-mb1-dcmiplev-si|1|1|--reference-order"
      "gungho_model|gm_moist_bell_mountain|gm-mb1-bell-si|1|1|--reference-order"
      "gungho_model|gm_moist_p2theta_vert_dry_control|gm-mb1-p2tv-dry-si|1|1|--reference-order"
      "gungho_model|gm_moist_p2theta_vert|gm-mb1-p2tv-si|1|1|--reference-order"
      "gungho_model|gm_moist_metoffice_options_sampled_eos|gm-mb2s-si|1|1|--reference-order"
      "gungho_model|gm_moist_metoffice_options|gm-mb2-si|1|1|--reference-order"
      "gungho_model|gm_moist_metoffice_options_8_threads|gm-mb2-si|1|8|--reference-order"
      "gungho_model|gm_moist_metoffice_options_mpi_6_ranks_2_threads|gm-mb2-si-mpi6|6|2|--reference-order"
      "gungho_model|gm_moist_metoffice_physics|gm-mbo-c24|1|1|--reference-order"
      "gungho_model|gm_moist_metoffice_physics_8_threads|gm-mbo-c24|1|8|--reference-order"
      "gungho_model|gm_moist_metoffice_physics_mpi_6_ranks_2_threads|gm-mbo-c24-mpi6|6|2|--reference-order"
      "gungho_model|gm_moist_metoffice_physics_c48_8_threads|gm-mbo-c48|1|8|--reference-order"
      "gungho_model|gm_moist_metoffice_physics_c48_mpi_6_ranks_2_threads|gm-mbo-c48-mpi6|6|2|--reference-order"
      "gungho_model|gm_baroclinic|gm-baroclinic-c24|1|4|--reference-order"
      "gungho_model|gm_baroclinic_alt3|gm-baroclinic-alt3-c24|1|4|--reference-order"
      "gungho_model|gm_baroclinic_c48_mpi_6_ranks|gm-baroclinic-c48-mpi6|6|1|--reference-order"
      "gungho_model|gm_baroclinic_random_perturbation|gm-baroclinic-pert-c24|1|1|--reference-order"
      "gungho_model|gm_baroclinic_random_perturbation_mpi_6_ranks|gm-baroclinic-pert-c24-mpi6|6|1|--reference-order"
      "gungho_model|gm_solid_body_rotation_l70_mpi_6_ranks|gm-sbr-c24-mpi6|6|1|--reference-order"
      "gungho_model|gm_solid_body_rotation_l70_alt3|gm-sbr-alt3-c24|1|4|--reference-order"
      "gungho_model|gm_dcmip301|gm-dcmip301-c24|1|4|--reference-order"
      "gungho_model|gm_dcmip301_runge_kutta|gm-rk-dcmip301-c24|1|4|--reference-order"
      "gungho_model|gm_held_suarez|gm-held-suarez-c24|1|4|--reference-order"
      "gungho_model|gm_held_suarez_mpi_6_ranks|gm-held-suarez-c24-mpi6|6|1|--reference-order"
      "gungho_model|gm_earth_like_mpi_6_ranks|gm-earth-like-c24-mpi6|6|1|--reference-order"
      "gungho_model|gm_tidally_locked_earth_damping_layer_mpi_6_ranks|gm-tidally-locked-earth-c24-mpi6|6|1|--reference-order"
      "gungho_model|gm_baroclinic_tr_bdf2|gm-baroclinic-tr-bdf2-c24|1|4|--reference-order"
      "gungho_model|gm_held_suarez_tr_bdf2_mpi_6_ranks|gm-held-suarez-tr-bdf2-c24-mpi6|6|1|--reference-order"
      "gungho_model|gm_solid_body_rotation_tr_bdf2_mpi_6_ranks|gm-sbr-tr-bdf2-c24-mpi6|6|1|--reference-order"
      "gungho_model|gm_shallow_hot_jupiter_conservation_mpi_6_ranks|gm-shallow-hot-jupiter-c24-mpi6|6|1|--reference-order"
      "gungho_model|gm_planar_skamarock_klemp_gravity_wave|gm-skamarock-klemp-bip300x8|1|2|--reference-order"
      "gungho_model|gm_planar_skamarock_klemp_gravity_wave_mpi_5_ranks|gm-skamarock-klemp-bip300x8-mpi5|5|1|--reference-order"
      "gungho_model|gm_planar_skamarock_klemp_tr_bdf2|gm-skamarock-klemp-tr-bdf2-bip300x8|1|2|--reference-order"
      "gungho_model|gm_planar_schar_mountain|gm-schar-bip200x8|1|4|--reference-order"
      "gungho_model|gm_planar_schar_mountain_tr_bdf2|gm-schar-tr-bdf2-bip200x8|1|4|--reference-order"
      "gungho_model|gm_planar_agnesi_mountain|gm-agnesi-bip120x8|1|4|--reference-order"
      "gungho_model|gm_planar_straka_density_current|gm-straka-bip256x8|1|4|--reference-order"
      "gungho_model|gm_planar_straka_alt3|gm-straka-alt3-bip256x8|1|4|--reference-order"
      "gungho_model|gm_planar_straka_tr_bdf2|gm-straka-tr-bdf2-bip256x8|1|4|--reference-order"
      "gungho_model|gm_planar_schar_consistent_metric|gm-schar-consistent-bip200x8|1|4|--reference-order"
      "gungho_model|gm_planar_schar_alt2_momentum_equation|gm-schar-alt2-bip100x4|1|3|--reference-order"
      "gungho_model|gm_planar_schar_alt2_mpi_5_ranks_3_threads|gm-schar-alt2-bip100x4-mpi5|5|3|--reference-order"
      "gungho_model|gm_planar_schar_alt2_discrete_elimination_debug_log|gm-schar-alt2-discrete-bip100x4|1|1|--reference-order"
      "gungho_model|gm_baroclinic_alt2_mpi_6_ranks_4_threads|gm-baroclinic-alt2-c24|6|4|--reference-order"
      "gungho_model|gm_solid_body_rotation_alt2_mpi_6_ranks|gm-sbr-alt2-c24|6|1|--reference-order"
      "gungho_model|gm_baroclinic_alt2_c24_mg_op_prepartitioned_mpi_6_ranks|gm-baroclinic-alt2-c24-op|6|1|--reference-order"
      "gungho_model|gm_solid_body_rotation_alt2_c24_mg_op_prepartitioned_6_ranks_4_threads|gm-sbr-alt2-c24-op|6|4|--reference-order"
      "gungho_model|gm_planar_skamarock_klemp_p1_element_order_1|gm-skamarock-klemp-p1-bip75x4|1|2|--reference-order"
      "gungho_model|gm_planar_skamarock_klemp_p1_debug_log|gm-skamarock-klemp-p1-dbg|1|1|--reference-order"
      "gungho_model|gm_planar_skamarock_klemp_ph1pv0|gm-skamarock-klemp-ph1pv0-bip75x4|1|1|--reference-order"
      "gungho_model|gm_planar_skamarock_klemp_ph0pv1|gm-skamarock-klemp-ph0pv1-bip75x4|1|1|--reference-order"
      "gungho_model|gm_planar_skamarock_klemp_p1_mpi_3_ranks_2_threads|gm-skamarock-klemp-p1-bip75x4-mpi3|3|2|--reference-order"
      "gungho_model|gm_planar_skamarock_klemp_p1_debug_log_mpi_3_ranks|gm-skamarock-klemp-p1-dbg-mpi3|3|1|--reference-order"
      "gungho_model|gm_planar_skamarock_klemp_ph1pv0_mpi_6_ranks_2_threads|gm-skamarock-klemp-ph1pv0-bip75x4-mpi6|6|2|--reference-order"
      "gungho_model|gm_planar_skamarock_klemp_ph0pv1_mpi_6_ranks_2_threads|gm-skamarock-klemp-ph0pv1-bip75x4-mpi6|6|2|--reference-order"
      "gungho_model|gm_planar_bryan_fritsch_dry|gm-bryan-fritsch-dry-bip200x10|1|4|--reference-order"
      "gungho_model|gm_planar_bryan_fritsch_dry_mpi_10_ranks|gm-bryan-fritsch-dry-bip200x10-mpi10|10|1|--reference-order"
      "gungho_model|gm_planar_bryan_fritsch_moist_saturated_profile|gm-bryan-fritsch-moist-bip200x10|1|4|--reference-order"
      "gungho_model|gm_planar_bryan_fritsch_moist_mpi_10_ranks|gm-bryan-fritsch-moist-bip200x10-mpi10|10|1|--reference-order"
      "gungho_model|gm_planar_grabowski_clark_unsaturated_profile|gm-grabowski-clark-bip200x10|1|4|--reference-order"
      "gungho_model|gm_planar_grabowski_clark_mpi_10_ranks|gm-grabowski-clark-bip200x10-mpi10|10|1|--reference-order"
      "gungho_model|gm_planar_warm3dbubble_mpi_5|gm-warm3dbubble-bip100x100-mpi5|5|1|--reference-order"
      "gungho_model|gm_planar_warm3dbubble_mpi_5_threads_3|gm-warm3dbubble-bip100x100-mpi5|5|3|--reference-order"
      "gungho_model|gm_planar_robert_moist_no_smagorinsky_mpi_5|gm-robert-moist-nosmag-bip100x8-mpi5|5|1|--reference-order"
      "gungho_model|gm_planar_robert_moist_smagorinsky_mpi_5|gm-robert-moist-smag-bip100x8-mpi5|5|1|--reference-order"
      "gungho_model|gm_planar_robert_moist_smagorinsky_mpi_5_threads_2|gm-robert-moist-smag-bip100x8-mpi5|5|2|--reference-order"
      "gungho_model|gm_planar_robert_moist_smagorinsky_100_steps_mpi_5|gm-robert-moist-smag-bip100x8-100-mpi5|5|2|--reference-order"
      "gungho_model|gm_planar_robert_moist_smagorinsky_300_levels_mpi_10|gm-robert-moist-smag-l300-bip200x8-mpi10|10|1|--reference-order"
      "gungho_model|gm_planar_rh_init_column|gm-rh-init-bip4x4|1|1|--reference-order"
      "gungho_model|gm_planar_force_profile_column|gm-force-profile-bip4x4|1|1|--reference-order"
      "gungho_model|gm_planar_force_profile_column_threads_2|gm-force-profile-bip4x4|1|2|--reference-order"
      "gungho_model|gm_planar_force_profile_column_mpi_2|gm-force-profile-bip4x4-mpi2|2|1|--reference-order"
      "gungho_model|gm_planar_geostrophic_column|gm-geostrophic-bip4x4|1|1|--reference-order"
      "gungho_model|gm_planar_geostrophic_column_mpi_2_threads_2|gm-geostrophic-bip4x4-mpi2|2|2|--reference-order"
      "gungho_model|gm_planar_relax_profile_column|gm-relax-profile-bip4x4|1|1|--reference-order"
      "gungho_model|gm_planar_relax_profile_column_mpi_2|gm-relax-profile-bip4x4-mpi2|2|1|--reference-order"
      "gungho_model|gm_planar_robert_moist_lam_mpi_5|gm-robert-moist-lam-bip100x8-mpi5|5|1|--reference-order"
      "gungho_model|gm_planar_robert_moist_lam_mpi_5_threads_2|gm-robert-moist-lam-bip100x8-mpi5|5|2|--reference-order"
      "gungho_model|gm_planar_straka_alt2_mpi_8|gm-straka-alt2-bip256x16-op-mpi8|8|1|--reference-order"
      "gungho_model|gm_planar_straka_alt2_mpi_8_threads_2|gm-straka-alt2-bip256x16-op-mpi8|8|2|--reference-order"
      "gungho_model|gm_planar_straka_rsolver64_threads_4|gm-straka-bip256x8-rsolver64|1|4|--reference-order"
      "gungho_model|gm_planar_straka_alt1_split_mol_stage|gm-straka-alt1-s1-bip256x4|1|1|--reference-order"
      "gungho_model|gm_planar_straka_alt1_split_mol_stage_threads_4|gm-straka-alt1-s1-bip256x4|1|4|--reference-order"
      "gungho_model|gm_planar_straka_alt1_vertical_sl_stage|gm-straka-alt1-s2-bip256x4|1|1|--reference-order"
      "gungho_model|gm_planar_straka_alt1|gm-straka-alt1-bip256x4|1|1|--reference-order"
      "gungho_model|gm_planar_straka_alt1_mpi_8|gm-straka-alt1-bip256x4-mpi8|8|1|--reference-order"
      "gungho_model|gm_planar_straka_alt1_mpi_8_threads_2|gm-straka-alt1-bip256x4-mpi8|8|2|--reference-order"
      "gungho_model|gm_moist_metoffice_options_initial_state|gm-mb2-notimestep|1|1|--reference-order"
      # lfric_atm, BOMEX single column (85 levels, 72 steps) with every
      # physics scheme off but the temperature forcing (ATM_PLAN.md stage 1)
      "gungho_model|atm_scm_bomex_nophys|atm/scm-bomex-nophys|1|1|--program-name=lfric_atm"
      # the same case with the full UM physics (boundary layer, JULES, microphysics, PC2, convection), and with theta
      # perturbed at random so the four columns differ (its perturbation is the Fortran run's: see run_regression.cmake)
      "gungho_model|atm_scm_bomex|atm/scm-bomex|1|1|--program-name=lfric_atm"
      "gungho_model|atm_scm_bomex_rand|atm/scm-bomex-rand|1|1|--program-name=lfric_atm"
      # the Met Office's gal10 configuration of BOMEX (ice microphysics tails, convection options)
      "gungho_model|atm_scm_gal10_bomex|atm/scm-gal10_bomex|1|1|--program-name=lfric_atm"
      # dry convective boundary layer: specified surface fluxes, no cloud, convection, microphysics or radiation
      "gungho_model|atm_scm_gal10_cbl_dry|atm/scm-gal10_cbl_dry|1|1|--program-name=lfric_atm"
      # Lambert-Lewis convection (conv_ll), temperature forcing and specified sea surface temperatures
      "gungho_model|atm_scm_llcs|atm/scm-llcs|1|1|--program-name=lfric_atm"
      "gungho_model|atm_scm_rad_gas|atm/scm-rad_gas|1|1|--program-name=lfric_atm"
      "gungho_model|atm_scm_gal10_seaice|atm/scm-gal10_seaice|1|1|--program-name=lfric_atm"
      "gungho_model|atm_scm_gal10_comp_tran_ref|atm/scm-gal10_comp_tran_ref|1|1|--program-name=lfric_atm"
      "gungho_model|atm_scm_gal10_sahara|atm/scm-gal10_sahara|1|1|--program-name=lfric_atm"
      "gungho_model|atm_scm_gal10_gabls4|atm/scm-gal10_gabls4|1|1|--program-name=lfric_atm"
      "gungho_model|atm_scm_gal10_toga|atm/scm-gal10_toga|1|1|--program-name=lfric_atm"
      "gungho_model|atm_scm_coma9_bomex|atm/scm-coma9_bomex|1|1|--program-name=lfric_atm"
      "gungho_model|atm_scm_coma9_toga|atm/scm-coma9_toga|1|1|--program-name=lfric_atm"
      "gungho_model|atm_scm_comorph_dev_bomex|atm/scm-comorph_dev_bomex|1|1|--program-name=lfric_atm"
      "gungho_model|atm_scm_comorph_dev_toga|atm/scm-comorph_dev_toga|1|1|--program-name=lfric_atm"
      "gungho_model|atm_scm_gal10_dice2|atm/scm-gal10_dice2|1|1|--program-name=lfric_atm"
      "gungho_model|atm_scm_gal10_snow|atm/scm-gal10_snow|1|1|--program-name=lfric_atm"
      "gungho_model|atm_scm_ral4_urban2t|atm/scm-ral4_urban2t|1|1|--program-name=lfric_atm"
      "gungho_model|atm_scm_ral4_moruses|atm/scm-ral4_moruses|1|1|--program-name=lfric_atm"
      "gungho_model|atm_scm_ral4_constrain|atm/scm-ral4_constrain|1|1|--program-name=lfric_atm"
      "gungho_model|atm_scm_gal10_cbl|atm/scm-gal10_cbl|1|1|--program-name=lfric_atm"
      "gungho_model|atm_scm_gal10_constrain|atm/scm-gal10_constrain|1|1|--program-name=lfric_atm"
      "gungho_model|atm_scm_ral4_comp_tran_ref|atm/scm-ral4_comp_tran_ref|1|1|--program-name=lfric_atm"
      "gungho_model|atm_scm_ral4_dice2|atm/scm-ral4_dice2|1|1|--program-name=lfric_atm"
      # the suite's scm_ukca_land (7-mode GLOMAP, offline oxidants, GC5 emissions) with RADAER on (its tables are Met Office data, linked as lut and precalc)
      "gungho_model|atm_scm_ukca_land|atm/scm-ukca_land|1|1|--program-name=lfric_atm"
      # scm_ukca_sea: the same chemistry and aerosol on 85 levels with the TOGA forcing and a 1200 s step, RADAER on
      "gungho_model|atm_scm_ukca_sea|atm/scm-ukca_sea|1|1|--program-name=lfric_atm"
      # the suite's scm_hd209458b (the hot Jupiter HD 209458b: 66 levels to 9000 km, a dry atmosphere, flexchem Burrows and Sharp gas
      # abundances read by the radiation), 120 steps, with the ga9 spectra in place of socrates-spectral hd209458b
      "gungho_model|atm_scm_hd209458b|atm/scm-hd209458b|1|1|--program-name=lfric_atm"
      # global C12 aquaplanet, dynamics only, 24 steps: horizontal transport predictor, SL outer transport
      "gungho_model|atm_glob_aqua_dyn|atm/glob-aqua-dyn|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dyn|atm/glob-gal10-dyn|1|1|--program-name=lfric_atm --reference-order"
      # global C12 aquaplanet with the full physics (PC2, tracer transport), 24 steps
      "gungho_model|atm_glob_aqua|atm/glob-aqua|1|1|--program-name=lfric_atm --reference-order"
      # global C12 with the gal10 physics (land tiles, spectral and orographic drag, sloping-surface radiation), 24 steps
      "gungho_model|atm_glob_gal10|atm/glob-gal10|1|1|--program-name=lfric_atm --reference-order"
      # glob-aqua on 6 processes (one cubed-sphere panel each): halo exchanges and owned-cell loops in the physics
      "gungho_model|atm_glob_aqua_mpi6|atm/glob-aqua-mpi6|6|1|--program-name=lfric_atm --reference-order"
      # glob-gal10 on 6 processes: land tiles and orographic drag across partitions
      "gungho_model|atm_glob_gal10_mpi6|atm/glob-gal10-mpi6|6|1|--program-name=lfric_atm --reference-order"
      # glob-gal10 with io.write_conservation_diag (nwp_gal10_debug-C12's cons_diag), 4 steps: the energy budgets and the
      # moisture_conservation_alg water lines at every call site
      "gungho_model|atm_glob_gal10_cons|atm/glob-gal10-cons|1|1|--program-name=lfric_atm --reference-order"
      # the same on 6 processes, nwp_gal10_debug-C12's layout
      "gungho_model|atm_glob_gal10_cons_mpi6|atm/glob-gal10-cons-mpi6|6|1|--program-name=lfric_atm --reference-order"
      # clim_gal10-C12's climate opt (UKCA aerosol, stochastic physics, time-varying CO2/CH4/N2O/CFC12/HFC134a, the energy
      # correction 'apply' with reset_hours 1 so that it is updated at steps 2 and 4 and heats the model at 3 and 4), 4 steps
      "gungho_model|atm_glob_gal10_clim|atm/glob-gal10-clim|1|1|--program-name=lfric_atm --reference-order"
      # glob-gal10-clim with COSP (l_cosp, 64 subcolumns) sampled through the case's own iodef.xml (the lfric_cosp file;
      # make_glob_cases.sh gal10-clim-cosp regenerates it): cosp_alg runs on every step, ISCCP and CALIPSO included
      "gungho_model|atm_glob_gal10_clim_cosp|atm/glob-gal10-clim-cosp|1|1|--program-name=lfric_atm --reference-order"
      # glob-gal10-clim-cosp with write_diag on and the lfric_cosp file the only active one (make_glob_cases.sh gal10-clim-cosp-out): the 16
      # cosp__* fields are written by output_diags_for_cosp and the port's lfric_cosp.nc is compared with the Fortran's value for value
      # (bitwise; UPSTREAM_ISSUES N35 for level 0 of calipso_total_backscatter, left out). The Fortran: install/lfric_atm.xios-par-notrap
      "gungho_model|atm_glob_gal10_clim_cosp_out|atm/glob-gal10-clim-cosp-out|1|1|--program-name=lfric_atm --reference-order"
      # the same on 6 ranks (one cubed-sphere panel each), against lfric_atm.xios-par-notrap on 6 ranks: XIOS writes one lfric_cosp.nc from the six
      "gungho_model|atm_glob_gal10_clim_cosp_out_mpi6|atm/glob-gal10-clim-cosp-out-mpi6|6|1|--program-name=lfric_atm --reference-order"
      # the ISCCP simulator alone (make_glob_cases.sh gal10-clim-cosp-isccp-out): the lfric_cosp file holds only cosp__sunlit_mask and
      # cosp__isccp_ctp_tau, so the CALIPSO diagnostics are empty fields and only ISCCP runs; the file is compared bit for bit
      "gungho_model|atm_glob_gal10_clim_cosp_isccp_out|atm/glob-gal10-clim-cosp-isccp-out|1|1|--program-name=lfric_atm --reference-order"
      # diag_always_on_sampling on (make_glob_cases.sh gal10-clim-cosp-always-out): every diagnostic is initialised, COSP and its 16 fields
      # included, though the lfric_cosp file lists two of them
      "gungho_model|atm_glob_gal10_clim_cosp_always_out|atm/glob-gal10-clim-cosp-always-out|1|1|--program-name=lfric_atm --reference-order"
      # the 24 steps of glob-gal10-clim-cosp-long with the COSP file written (averaged over all 24 steps)
      "gungho_model|atm_glob_gal10_clim_cosp_long_out|atm/glob-gal10-clim-cosp-long-out|1|1|--program-name=lfric_atm --reference-order"
      # the same for 11 steps (make_glob_cases.sh gal10-clim-cosp-hi): mid and high CALIPSO cloud, ice, ice below 273.15 K and the
      # phase of levels 1-23, which the first 4 steps never reach; also the UKCA snow scavenging and mode-merging budget branches
      "gungho_model|atm_glob_gal10_clim_cosp_hi|atm/glob-gal10-clim-cosp-hi|1|1|--program-name=lfric_atm --reference-order"
      # the same for 24 steps (make_glob_cases.sh gal10-clim-cosp-long): past step 12, with the UKCA nucleation branches
      "gungho_model|atm_glob_gal10_clim_cosp_long|atm/glob-gal10-clim-cosp-long|1|1|--program-name=lfric_atm --reference-order"
      # nwp_gal10-tr_bdf2 with write_conservation_diag: moisture_conservation_alg at the TR and BDF2 solve stages
      "gungho_model|atm_glob_gal10_trbdf2_cons|atm/glob-gal10-trbdf2-cons|1|1|--program-name=lfric_atm --reference-order"
      # glob-gal10 on 4 threads: the radiation segments run in parallel
      "gungho_model|atm_glob_gal10_threads_4|atm/glob-gal10|1|4|--program-name=lfric_atm --reference-order"
      # glob-aqua and glob-gal10 on 8 threads (the GPU build's host physics runs on them)
      "gungho_model|atm_glob_aqua_threads_8|atm/glob-aqua|1|8|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_threads_8|atm/glob-gal10|1|8|--program-name=lfric_atm --reference-order"
      # the suite's nwp_gal10-C12 (80 km L70 grid, wind_mono_top) from an analytic start, 24 steps
      "gungho_model|atm_glob_gal10_80km|atm/glob-gal10-80km|1|1|--program-name=lfric_atm --reference-order"
      # the suite's nwp_coma9-C12 and nwp_comorph_tb-C12 (CoMorph, graupel transported, prognostic precip fraction)
      "gungho_model|atm_glob_coma9|atm/glob-coma9|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_comorph_tb|atm/glob-comorph-tb|1|1|--program-name=lfric_atm --reference-order"
      # nwp_gal10_regrav, nwp_gal10-pert, and nwp_casim (CASIM microphysics, its numbers transported)
      "gungho_model|atm_glob_gal10_regrav|atm/glob-gal10-regrav|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_pert|atm/glob-gal10-pert|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_casim|atm/glob-casim|1|1|--program-name=lfric_atm --reference-order"
      # nwp_gal10-chebyshev: the Chebyshev mixed solver
      "gungho_model|atm_glob_gal10_chebyshev|atm/glob-gal10-chebyshev|1|1|--program-name=lfric_atm --reference-order"
      # nwp_gal10_mol: method-of-lines transport (SSP3, Koren limiters, extended mesh, consistent moisture)
      "gungho_model|atm_glob_gal10_mol|atm/glob-gal10-mol|6|1|--program-name=lfric_atm --reference-order"
      # nwp_gc6 at C24 with sea ice in all five categories (several categories through JULES)
      "gungho_model|atm_glob_gc6|atm/glob-gc6|1|1|--program-name=lfric_atm --reference-order"
      # thai_ben1-C48_MG's isot_dry_atm start (TRAPPIST-1e constants, tidally locked orbit, dry, L38 40 km) with the ga9 spectra, 4 steps
      "gungho_model|atm_glob_thai_isot|atm/glob-thai-isot|1|1|--program-name=lfric_atm --reference-order"
      # camembert_case3_gj1214b-C12 (a sub-Neptune: the grey surface warmed by an internal flux, surf_temp_forcing 'int_flux', the gases from a
      # stand-in file, ancil_option 'idealised') with the ga9 spectra, 24 steps; and with the flux from a file too
      "gungho_model|atm_glob_camembert|atm/glob-camembert|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_camembert_nonuni|atm/glob-camembert-nonuni|1|1|--program-name=lfric_atm --reference-order"
      # hd209458b-C24 (the hot Jupiter HD 209458b on C24, 66 levels to 9000 km, flexchem) as the suite runs it: 6 ranks, all 120 steps, with the ga9 spectra
      "gungho_model|atm_glob_hd209458b|atm/glob-hd209458b|6|1|--program-name=lfric_atm --reference-order"
      # nwp_gal10 with GLOMAP-mode dust (aerosol um, glomap_mode dust_and_clim): the UKCA aerosol step
      "gungho_model|atm_glob_gal10_glomap|atm/glob-gal10-glomap|1|1|--program-name=lfric_atm --reference-order"
      # nwp_gal10 with full UKCA (glomap_mode ukca, 7-mode GLOMAP, chem_scheme offline_ox) and RADAER on: chemistry and aerosol
      "gungho_model|atm_glob_gal10_ukca|atm/glob-gal10-ukca|1|1|--program-name=lfric_atm --reference-order"
      # the same for 24 steps (make_glob_cases.sh gal10-ukca-long): past step 12, where the Vehkamaki and the boundary-layer
      # nucleation branches of ukca_calcnucrate first run
      "gungho_model|atm_glob_gal10_ukca_long|atm/glob-gal10-ukca-long|1|1|--program-name=lfric_atm --reference-order"
      # the same 24 steps on 6 ranks (make_glob_cases.sh gal10-ukca-long-mpi6): the 10 m wind speed of partition-edge columns
      # depends on the annexed values of the face areas dA the boundary layer reads (never exchanged in this configuration; Finding 13)
      "gungho_model|atm_glob_gal10_ukca_long_mpi6|atm/glob-gal10-ukca-long-mpi6|6|1|--program-name=lfric_atm --reference-order"
      # nwp_gal10-C12 started from the suite's real C12 L70 start dump (fd_start_dump; reached through the case's `dump` link), no ancillaries
      "gungho_model|atm_glob_gal10_dump|atm/glob-gal10-dump|1|1|--program-name=lfric_atm --reference-order"
      # the same on 6 ranks, against the Fortran lfric_atm.xios-par on 6 ranks (the parallel-NetCDF XIOS reads the dump on several ranks)
      "gungho_model|atm_glob_gal10_dump_mpi6|atm/glob-gal10-dump-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil|atm/glob-gal10-dump-ancil|1|1|--program-name=lfric_atm --reference-order"
      # the same on 6 ranks (the stand-in ancillaries converted to NetCDF-4 for the parallel XIOS), against lfric_atm.xios-par on 6 ranks
      "gungho_model|atm_glob_gal10_dump_ancil_mpi6|atm/glob-gal10-dump-ancil-mpi6|6|1|--program-name=lfric_atm --reference-order"
      # radiation topography 'horizon' (the regional tasks' 16 horizon directions, one layer): horizon_angle and horizon_aspect read from the
      # orography ancillary, set_topography, the sun's horizon shading in illuminate, the skyview-corrected longwave; 1 rank and 6 ranks
      "gungho_model|atm_glob_gal10_dump_ancil_horizon|atm/glob-gal10-dump-ancil-horizon|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_horizon_mpi6|atm/glob-gal10-dump-ancil-horizon-mpi6|6|1|--program-name=lfric_atm --reference-order"
      # lake water conservation (nwp_gc6, clim_gc6): the lake evaporation of the globe taken from the bottom soil layer of the moist land points;
      # the lake evaporation and soil moisture change are written (the Fortran needs diagnostics on for lake_evap's write) and compared bit for bit
      "gungho_model|atm_glob_gal10_dump_ancil_lake|atm/glob-gal10-dump-ancil-lake|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_lake_mpi6|atm/glob-gal10-dump-ancil-lake-mpi6|6|1|--program-name=lfric_atm --reference-order"
      # the same with ancil_option 'updating' (8 steps from 2021-04-15 21:00, calendar origin 2021-03-16): the time axes populate at midnight
      # (step 6, also a record boundary) and re-read their records on their update frequency (aerosols 2 h, ozone 3 h)
      "gungho_model|atm_glob_gal10_dump_ancil_upd|atm/glob-gal10-dump-ancil-upd|1|1|--program-name=lfric_atm --reference-order"
      # the same with the other updating ancillary paths (make_glob_cases.sh gal10-dump-ancil-clim; synthetic ancillaries): the
      # observed albedos (l_albedo_obs), the offline oxidants, the EasyAerosol climatologies (extra radiation aerosol mode, five-day
      # population) and the GC5 UKCA emissions, with the monthly records re-read at the step-6 boundary (origin 2021-01-16)
      "gungho_model|atm_glob_gal10_dump_ancil_clim|atm/glob-gal10-dump-ancil-clim|1|1|--program-name=lfric_atm --reference-order"
      # the prognostic murk aerosol (the ral4 suite's murk option): its emission from a monthly ancillary (synthetic stand-in), the
      # boundary-layer mixing (tracer_mix), advection as a last_pos tracer and the scavenging in the large-scale precipitation
      "gungho_model|atm_glob_gal10_dump_ancil_murk|atm/glob-gal10-dump-ancil-murk|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_murk_vis_out|atm/glob-gal10-dump-ancil-murk-vis-out|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_murk_casim_vis_out|atm/glob-gal10-dump-ancil-murk-casim-vis-out|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_murk_3d_out|atm/glob-gal10-dump-ancil-murk-3d-out|1|1|--program-name=lfric_atm --reference-order"
      # the same with CASIM microphysics (casim_cdnc_opt fixed): the murk washed out by the rain and snow falling, in casim_kernel
      "gungho_model|atm_glob_gal10_dump_ancil_murk_casim|atm/glob-gal10-dump-ancil-murk-casim|1|1|--program-name=lfric_atm --reference-order"
      # with ancil_option 'updating' over 8 steps (the monthly emission re-read at the step-6 boundary)
      "gungho_model|atm_glob_gal10_dump_ancil_murk_upd|atm/glob-gal10-dump-ancil-murk-upd|1|1|--program-name=lfric_atm --reference-order"
      # the two on 6 ranks (8 steps; the monthly records re-read at the step-6 boundary): against lfric_atm.xios-par on 6 ranks
      "gungho_model|atm_glob_gal10_dump_ancil_upd_mpi6|atm/glob-gal10-dump-ancil-upd-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_clim_mpi6|atm/glob-gal10-dump-ancil-clim-mpi6|6|1|--program-name=lfric_atm --reference-order"
      # the murk cases on 6 ranks (against lfric_atm.xios-par; the updating one re-reads the monthly emission at the step-6 boundary)
      "gungho_model|atm_glob_gal10_dump_ancil_murk_mpi6|atm/glob-gal10-dump-ancil-murk-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_murk_upd_mpi6|atm/glob-gal10-dump-ancil-murk-upd-mpi6|6|1|--program-name=lfric_atm --reference-order"
      # the same ancillary set with the StratTrop chemistry (UKCA photolysis by FastJX on the chemistry steps 2, 4, 6, 8)
      "gungho_model|atm_glob_gal10_dump_strattrop|atm/glob-gal10-dump-strattrop|1|1|--program-name=lfric_atm --reference-order"
      # the same on 6 ranks (UKCA StratTrop chemistry and FastJX across partitions), against lfric_atm.xios-par on 6 ranks
      "gungho_model|atm_glob_gal10_dump_strattrop_mpi6|atm/glob-gal10-dump-strattrop-mpi6|6|1|--program-name=lfric_atm --reference-order"
      # StratTrop with one option changed (8 steps each; reference/scripts/make_glob_cases.sh gal10-dump-strattrop-<name>):
      # the bimodal cloud scheme in place of PC2 (the convective cloud amount and water path then enter the photolysis); FastJX with the
      # solar cycle (observed, fjx_solcyc_type 1, and the repeated average cycle, 2). (The prescribed photolysis, photol_scheme 'prescribed',
      # cannot be run by the Fortran: UPSTREAM_ISSUES N40.)
      "gungho_model|atm_glob_gal10_dump_strattrop_nopc2|atm/glob-gal10-dump-strattrop-nopc2|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_strattrop_solcyc|atm/glob-gal10-dump-strattrop-solcyc|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_strattrop_solcyc_avg|atm/glob-gal10-dump-strattrop-solcyc-avg|1|1|--program-name=lfric_atm --reference-order"
      # the climate ancillary set with easyaerosol_cdnc (the droplet number read from a climatology) and with the GC3 emission set
      "gungho_model|atm_glob_gal10_dump_ancil_clim_cdnc|atm/glob-gal10-dump-ancil-clim-cdnc|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_clim_gc3|atm/glob-gal10-dump-ancil-clim-gc3|1|1|--program-name=lfric_atm --reference-order"
      # the same, with RADAER on (its look-up tables linked as lut and precalc), on 6 processes: the aerosol optical properties across partitions
      "gungho_model|atm_glob_gal10_ukca_mpi6|atm/glob-gal10-ukca-mpi6|6|1|--program-name=lfric_atm --reference-order"
      # as atm_glob_gal10_ukca with CASIM microphysics, its droplet activation from the UKCA aerosol (casim_ukca)
      "gungho_model|atm_glob_gal10_casim_ukca|atm/glob-gal10-casim-ukca|1|1|--program-name=lfric_atm --reference-order"
      # nwp_gal10 with stochastic physics (SPT with MSE conservation, SKEB with the finite-difference options, the
      # climate configurations' lowres_stp settings) at the fast placement
      "gungho_model|atm_glob_gal10_ckpt_w4|atm/glob-gal10-ckpt-w4|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_ckpt_w5|atm/glob-gal10-ckpt-w5|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_ckpt_r4|atm/glob-gal10-ckpt-r4|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_ckpt_r5|atm/glob-gal10-ckpt-r5|1|1|--program-name=lfric_atm --reference-order"
      # the same on 6 ranks (Fortran lfric_atm.xios-par-notrap)
      "gungho_model|atm_glob_gal10_ckpt_w4_mpi6|atm/glob-gal10-ckpt-w4-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_ckpt_w5_mpi6|atm/glob-gal10-ckpt-w5-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_ckpt_r4_mpi6|atm/glob-gal10-ckpt-r4-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_ckpt_r5_mpi6|atm/glob-gal10-ckpt-r5-mpi6|6|1|--program-name=lfric_atm --reference-order"
      # the same with stochastic physics (SPT and SKEB): the checkpoint also holds the random seed and the spectral arrays
      "gungho_model|atm_glob_gal10_stph_ckpt_w2|atm/glob-gal10-stph-ckpt-w2|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_stph_ckpt_w3|atm/glob-gal10-stph-ckpt-w3|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_stph_ckpt_r2|atm/glob-gal10-stph-ckpt-r2|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_stph_ckpt_r3|atm/glob-gal10-stph-ckpt-r3|1|1|--program-name=lfric_atm --reference-order"
      # glob-gal10 with the age-of-air tracer and the energy correction: the checkpoint holds ageofair and temperature_correction_rate
      "gungho_model|atm_glob_gal10_ageenc_ckpt_w2|atm/glob-gal10-ageenc-ckpt-w2|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_ageenc_ckpt_w3|atm/glob-gal10-ageenc-ckpt-w3|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_ageenc_ckpt_r2|atm/glob-gal10-ageenc-ckpt-r2|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_ageenc_ckpt_r3|atm/glob-gal10-ageenc-ckpt-r3|1|1|--program-name=lfric_atm --reference-order"
      # glob-gal10-clim (climate physics: offline oxidants, aerosol precursors, GLOMAP-UKCA, emissions, RADAER diagnostics) checkpoint and restart
      "gungho_model|atm_glob_gal10_clim_ckpt_w2|atm/glob-gal10-clim-ckpt-w2|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_clim_ckpt_w3|atm/glob-gal10-clim-ckpt-w3|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_clim_ckpt_r2|atm/glob-gal10-clim-ckpt-r2|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_clim_ckpt_r3|atm/glob-gal10-clim-ckpt-r3|1|1|--program-name=lfric_atm --reference-order"
      # glob-gal10-dump-ancil (the start dump and the stand-in ancillaries, ancil_option fixed) checkpoint and restart: the restart reads neither
      "gungho_model|atm_glob_gal10_dump_ancil_ckpt_w2|atm/glob-gal10-dump-ancil-ckpt-w2|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_ckpt_w3|atm/glob-gal10-dump-ancil-ckpt-w3|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_ckpt_r2|atm/glob-gal10-dump-ancil-ckpt-r2|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_ckpt_r3|atm/glob-gal10-dump-ancil-ckpt-r3|1|1|--program-name=lfric_atm --reference-order"
      # a new run whose start dump is the checkpoint of step 2 (init_option 'checkpoint_dump', the suite's cycling tasks), with the sea surface
      # temperature, sea ice and snow from stand-in analyses (the sources 'surf'), and with the climatologies
      "gungho_model|atm_glob_gal10_ckptdump|atm/glob-gal10-ckptdump|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_ckptdump_anc|atm/glob-gal10-ckptdump-anc|1|1|--program-name=lfric_atm --reference-order"
      # updating ancillaries with daily series of the sea surface temperature and sea ice (the climate tasks' reynolds opt) and amip_ice_thick
      "gungho_model|atm_glob_gal10_dump_ancil_upd_reynolds|atm/glob-gal10-dump-ancil-upd-reynolds|1|1|--program-name=lfric_atm --reference-order"
      # the same on 6 ranks (Fortran lfric_atm.xios-par-notrap)
      "gungho_model|atm_glob_gal10_dump_ancil_ckpt_w2_mpi6|atm/glob-gal10-dump-ancil-ckpt-w2-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_ckpt_w3_mpi6|atm/glob-gal10-dump-ancil-ckpt-w3-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_ckpt_r2_mpi6|atm/glob-gal10-dump-ancil-ckpt-r2-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_ckpt_r3_mpi6|atm/glob-gal10-dump-ancil-ckpt-r3-mpi6|6|1|--program-name=lfric_atm --reference-order"
      # the murk case's checkpoints (steps 2 and 3): the checkpoint holds the murk, which no checksum does (the only check of its values). No restart
      # cases: the Fortran restart stops with SIGFPE in tracer_emission_alg, murk_source being unset (UPSTREAM_ISSUES N39)
      "gungho_model|atm_glob_gal10_dump_ancil_murk_upd_ckpt_w2|atm/glob-gal10-dump-ancil-murk-upd-ckpt-w2|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_murk_upd_ckpt_w3|atm/glob-gal10-dump-ancil-murk-upd-ckpt-w3|1|1|--program-name=lfric_atm --reference-order"
      # glob-gal10-casim-ukca (CASIM with the UKCA aerosol) checkpoint and restart: the checkpoint holds the five CASIM number fields
      "gungho_model|atm_glob_gal10_casim_ukca_ckpt_w2|atm/glob-gal10-casim-ukca-ckpt-w2|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_casim_ukca_ckpt_w3|atm/glob-gal10-casim-ukca-ckpt-w3|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_casim_ukca_ckpt_r2|atm/glob-gal10-casim-ukca-ckpt-r2|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_casim_ukca_ckpt_r3|atm/glob-gal10-casim-ukca-ckpt-r3|1|1|--program-name=lfric_atm --reference-order"
      # the same on 6 ranks
      "gungho_model|atm_glob_gal10_casim_ukca_ckpt_w2_mpi6|atm/glob-gal10-casim-ukca-ckpt-w2-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_casim_ukca_ckpt_w3_mpi6|atm/glob-gal10-casim-ukca-ckpt-w3-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_casim_ukca_ckpt_r2_mpi6|atm/glob-gal10-casim-ukca-ckpt-r2-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_casim_ukca_ckpt_r3_mpi6|atm/glob-gal10-casim-ukca-ckpt-r3-mpi6|6|1|--program-name=lfric_atm --reference-order"
      # glob-gal10-dump-strattrop (StratTrop chemistry, FastJX photolysis, start dump, updating ancillaries) checkpoint at steps 4 and 5 and restart to step 8 (a restart re-populates the time-varying ancillaries)
      "gungho_model|atm_glob_gal10_dump_strattrop_ckpt_w4|atm/glob-gal10-dump-strattrop-ckpt-w4|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_strattrop_ckpt_w5|atm/glob-gal10-dump-strattrop-ckpt-w5|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_strattrop_ckpt_w6|atm/glob-gal10-dump-strattrop-ckpt-w6|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_strattrop_ckpt_r4|atm/glob-gal10-dump-strattrop-ckpt-r4|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_strattrop_ckpt_r5|atm/glob-gal10-dump-strattrop-ckpt-r5|1|1|--program-name=lfric_atm --reference-order"
      # the same on 6 ranks
      "gungho_model|atm_glob_gal10_dump_strattrop_ckpt_w4_mpi6|atm/glob-gal10-dump-strattrop-ckpt-w4-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_strattrop_ckpt_w5_mpi6|atm/glob-gal10-dump-strattrop-ckpt-w5-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_strattrop_ckpt_r4_mpi6|atm/glob-gal10-dump-strattrop-ckpt-r4-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_strattrop_ckpt_r5_mpi6|atm/glob-gal10-dump-strattrop-ckpt-r5-mpi6|6|1|--program-name=lfric_atm --reference-order"
      # glob-gal10-clim-cosp (COSP on, its diagnostics in an XIOS file): checkpoint and restart; with n_cosp_step 1 the lit fraction is not checkpointed
      "gungho_model|atm_glob_gal10_clim_cosp_ckpt_w2|atm/glob-gal10-clim-cosp-ckpt-w2|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_clim_cosp_ckpt_w3|atm/glob-gal10-clim-cosp-ckpt-w3|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_clim_cosp_ckpt_r2|atm/glob-gal10-clim-cosp-ckpt-r2|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_clim_cosp_ckpt_r3|atm/glob-gal10-clim-cosp-ckpt-r3|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_clim_cosp_ckpt_w2_mpi6|atm/glob-gal10-clim-cosp-ckpt-w2-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_clim_cosp_ckpt_w3_mpi6|atm/glob-gal10-clim-cosp-ckpt-w3-mpi6|6|1|--program-name=lfric_atm --reference-order"
      # the restarts on 6 ranks
      "gungho_model|atm_glob_gal10_clim_cosp_ckpt_r2_mpi6|atm/glob-gal10-clim-cosp-ckpt-r2-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_clim_cosp_ckpt_r3_mpi6|atm/glob-gal10-clim-cosp-ckpt-r3-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_stph|atm/glob-gal10-stph|1|1|--program-name=lfric_atm --reference-order"
      # the same on 6 ranks, against the Fortran on 6 ranks (the result depends on the decomposition: UPSTREAM_ISSUES N14)
      "gungho_model|atm_glob_gal10_stph_np6|atm/glob-gal10-stph-np6|6|1|--program-name=lfric_atm --reference-order"
      # the finite-element SKEB options (skeb_main_alg_mod.x90's 'fe' branches): the numerical dissipation (skeb_ndisp_alg), the
      # rotational increments (projection to W1V, strong curl), the divergent ones (weak gradient, mass-matrix solve), then all
      # three, and all three on 6 ranks
      "gungho_model|atm_glob_gal10_stph_fe_nd|atm/glob-gal10-stph-fe-nd|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_stph_fe_rot|atm/glob-gal10-stph-fe-rot|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_stph_fe_div|atm/glob-gal10-stph-fe-div|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_stph_fe_all|atm/glob-gal10-stph-fe-all|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_stph_fe_all_np6|atm/glob-gal10-stph-fe-all-np6|6|1|--program-name=lfric_atm --reference-order"
      # ral4 on the rotated-pole SE-UK limited area (lon-lat mesh, onion-layer LBCs, analytic boundary data, native
      # W2 wind transport on the sphere), stochastic physics off
      "gungho_model|atm_lam_ral4_seuk_nobl|atm/lam-ral4-seuk-nobl|1|1|--program-name=lfric_atm --reference-order"
      # the same with stochastic physics (the boundary-layer perturbations, which this case never switches on: the
      # surface is cooler than the air)
      "gungho_model|atm_lam_ral4_seuk|atm/lam-ral4-seuk|1|1|--program-name=lfric_atm --reference-order"
      # the same with a surface warmer than the air and blpert_noncumulus_points, so that the perturbations are made
      "gungho_model|atm_lam_ral4_seuk_blpert|atm/lam-ral4-seuk-blpert|1|1|--program-name=lfric_atm --reference-order"
      # ral4 on seuk_MG with the TR-BDF2 stepper (tr_bdf2_big_ral: dt 150 s)
      "gungho_model|atm_lam_ral4_tr_bdf2_seuk|atm/lam-ral4-tr_bdf2-seuk|1|1|--program-name=lfric_atm --reference-order"
      # ral_dev on seuk_MG: the blending only by shallow cumulus' cloud top (blend_cth_shcu_only), Smagorinsky mixing at
      # the end of the step with the boundary layer's coefficients, transport without native W2 winds
      "gungho_model|atm_lam_ral_dev_seuk|atm/lam-ral_dev-seuk|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_lam_ral4_ens_seuk|atm/lam-ral4_ens-seuk|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_lam_3dte_seuk|atm/lam-3dte-seuk|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_lam_ral4_mixmol_seuk|atm/lam-ral4_mixmol-seuk|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_lam_ral4_var_seuk|atm/lam-ral4-var_seuk|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_lam_ral4_2T_seuk|atm/lam-ral4-2T-seuk|8|2|--program-name=lfric_atm --reference-order"
      # the seuk_MG limited-area model: checkpoint at steps 3 and 4 and restart to step 8. With the LBCs read from the (stand-in) file no LBC field
      # is checkpointed and the restart equals the Fortran straight run; with analytic LBCs the lbc_* and boundary_* fields are checkpointed, and the Fortran restart
      # rebuilds them from the restart state (init_lbcs_analytic_alg after the read), so it differs from its straight run (the port does the same)
      "gungho_model|atm_lam_ral4_lbcfile_seuk_ckpt_w3|atm/lam-ral4-lbcfile-seuk-ckpt-w3|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_lam_ral4_lbcfile_seuk_ckpt_w4|atm/lam-ral4-lbcfile-seuk-ckpt-w4|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_lam_ral4_lbcfile_seuk_ckpt_r3|atm/lam-ral4-lbcfile-seuk-ckpt-r3|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_lam_ral4_lbcfile_seuk_ckpt_r4|atm/lam-ral4-lbcfile-seuk-ckpt-r4|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_lam_ral4_seuk_ckpt_w3|atm/lam-ral4-seuk-ckpt-w3|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_lam_ral4_seuk_ckpt_w4|atm/lam-ral4-seuk-ckpt-w4|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_lam_ral4_seuk_ckpt_r3|atm/lam-ral4-seuk-ckpt-r3|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_lam_ral4_seuk_ckpt_r4|atm/lam-ral4-seuk-ckpt-r4|1|1|--program-name=lfric_atm --reference-order"
      # ral4 on seuk_MG with transport_overwrite_freq 'all' (the half-step fields and x/y reference masses overwritten too)
      "gungho_model|atm_lam_ral4_ovall_seuk|atm/lam-ral4-seuk-ovall|1|1|--program-name=lfric_atm --reference-order"
      # ral4 on seuk_MG with the LBCs read from a stand-in file (lbc_option 'um2lfric_file'; reference/scripts/make_standin_lbcs.py:
      # 5 records 150 s apart, 8 steps of 60 s, the file's window of records re-read every 4 minutes): time interpolation between
      # records, the winds combined, the mixing ratios and the hydrostatic balance of the boundary region
      "gungho_model|atm_lam_ral4_lbcfile_seuk|atm/lam-ral4-lbcfile-seuk|1|1|--program-name=lfric_atm --reference-order"
      # the same on 8 ranks with 2 threads as lam-ral4-2T-seuk (the Fortran: lfric_atm.xios-par, whose parallel-NetCDF XIOS reads the LBC file
      # on several ranks; the file is the NetCDF-4 copy of the stand-in)
      "gungho_model|atm_lam_ral4_lbcfile_2T_seuk|atm/lam-ral4-lbcfile-2T-seuk|8|2|--program-name=lfric_atm --reference-order"
      # nwp_gal10 with the moist TR-BDF2 timestep (tracers over the whole step in the BDF2 stage)
      "gungho_model|atm_glob_gal10_trbdf2|atm/glob-gal10-trbdf2|6|1|--program-name=lfric_atm --reference-order"
      # nwp_gal10 with the incremental analysis update from a stand-in increment file (reference/scripts/make_standin_iau.py): the
      # increments weighted over a window of 4 steps (iau_mode 'time_window', with PC2 cloud assimilation), and added at once to
      # the initial state (iau_mode 'instantaneous'); 1 process (the 6-rank cases are below)
      "gungho_model|atm_glob_gal10_iau|atm/glob-gal10-iau|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_iau_inst|atm/glob-gal10-iau-inst|1|1|--program-name=lfric_atm --reference-order"
      # the suite's cycling opts (rose-app-da.conf, -eda.conf, -eda_jada.conf) on stand-in increment files, scaled to 8 steps:
      # 'instantaneous' with additive inflation and bias correction applied as tendencies every step, their files (multifile_io)
      # read at the initialisation and replaced at steps 3, 4 and 5
      "gungho_model|atm_glob_gal10_iau_da|atm/glob-gal10-iau-da|1|1|--program-name=lfric_atm --reference-order"
      # a DA outer loop application (iau_outerloop): the analysis increments are not read, not added to the initial state and the collection is
      # not removed (instantaneous, without and with additive inflation and bias correction); time_window and time_mixed with control-pert
      # increments stop in the Fortran on the unset fields (UPSTREAM_ISSUES N45)
      "gungho_model|atm_glob_gal10_iau_inst_outer|atm/glob-gal10-iau-inst-outer|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_iau_da_outer|atm/glob-gal10-iau-da-outer|1|1|--program-name=lfric_atm --reference-order"
      # 'time_mixed' (analysis increments at the initialisation, control-pert increments over the window, as tendencies), the
      # level-one temperature with snow on four tiles, and dry-density increments
      "gungho_model|atm_glob_gal10_iau_mixed|atm/glob-gal10-iau-mixed|1|1|--program-name=lfric_atm --reference-order"
      # 'time_window' with the analysis increments in three files (the second and third read at steps 2 and 3), pert increments,
      # additive inflation, bias correction, level-one temperature and the land-surface and SST increments, on the C12 start dump
      # with stand-in ancillaries
      "gungho_model|atm_glob_gal10_iau_eda|atm/glob-gal10-iau-eda|1|1|--program-name=lfric_atm --reference-order"
      # glob-gal10-iau and glob-gal10-iau-eda on 6 ranks (the parallel-NetCDF XIOS reads the increment files; the stand-in files converted to NetCDF-4)
      "gungho_model|atm_glob_gal10_iau_mpi6|atm/glob-gal10-iau-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_iau_eda_mpi6|atm/glob-gal10-iau-eda-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_iau_inst_mpi6|atm/glob-gal10-iau-inst-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_iau_da_mpi6|atm/glob-gal10-iau-da-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_iau_mixed_mpi6|atm/glob-gal10-iau-mixed-mpi6|6|1|--program-name=lfric_atm --reference-order"
      # nwp_gal10 with nudging of theta and the wind towards a reference file (reference/scripts/make_standin_nudging.py): the
      # newtonian method (theta_forcing and wind_forcing 'nudging', relaxation time 1 h, spin-up 1 h to 2 h), 1 process
      "gungho_model|atm_glob_gal10_nudge_newtonian|atm/glob-gal10-nudge-newtonian|1|1|--program-name=lfric_atm --reference-order"
      # the same with the spectral method (nudging_method 'convolution': the difference to the reference filtered by a Legendre
      # series with a Gaussian envelope over a 13 x 13 region stencil, wavenumbers 2 to 20)
      "gungho_model|atm_glob_gal10_nudge_spectral|atm/glob-gal10-nudge-spectral|1|1|--program-name=lfric_atm --reference-order"
      # the coarse variants (the suite's nudging-newtonian-coarse and nudging-spectral-coarse: coarse_nudging, nudging mesh
      # multigrid_l2, a stand-in file on the coarse mesh) on a C12 multigrid mesh whose multigrid_l2 is C3: the fields, Exner,
      # theta and the tropopause mapped to the nudging mesh (restriction), relaxation there, the increment prolonged back
      # (prolong_scalar_simple, linear recovery); the spectral stencil extent 4 as the suite's
      "gungho_model|atm_glob_gal10_nudge_newtonian_coarse|atm/glob-gal10-nudge-newtonian-coarse|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_nudge_spectral_coarse|atm/glob-gal10-nudge-spectral-coarse|1|1|--program-name=lfric_atm --reference-order"
      # coarse nudging variants (make_glob_cases.sh): the nudging mesh with analytic orography (-orog), at ratios 3 and 2 (-r3, -r2: C4 and C6 from C12),
      # (the prime mesh itself as the nudging mesh, -prime, is a Fortran error 'Identical source and target meshes.'; the port refuses the same)
      "gungho_model|atm_glob_gal10_nudge_newtonian_coarse_orog|atm/glob-gal10-nudge-newtonian-coarse-orog|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_nudge_spectral_coarse_orog|atm/glob-gal10-nudge-spectral-coarse-orog|1|1|--program-name=lfric_atm --reference-order"
      # coarse nudging with ancillary orography (orog_init_option 'ancil'; start dump and stand-in ancillaries): the surface altitude mapped down to the nudging mesh
      "gungho_model|atm_glob_gal10_nudge_newtonian_coarse_aorog|atm/glob-gal10-nudge-newtonian-coarse-aorog|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_nudge_spectral_coarse_aorog|atm/glob-gal10-nudge-spectral-coarse-aorog|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_nudge_newtonian_coarse_r3|atm/glob-gal10-nudge-newtonian-coarse-r3|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_nudge_spectral_coarse_r3|atm/glob-gal10-nudge-spectral-coarse-r3|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_nudge_newtonian_coarse_r2|atm/glob-gal10-nudge-newtonian-coarse-r2|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_nudge_spectral_coarse_r2|atm/glob-gal10-nudge-spectral-coarse-r2|1|1|--program-name=lfric_atm --reference-order"
      # the suite's nwp_gal10_coarse_aero and _threaded: the GLOMAP climatology, stratospheric aerosol and RADAER chain and the ozone and
      # aerosol ancillaries on a coarser mesh (coarse_rad_aerosol; C3 under C12), with the end checkpoint compared too. -nodust: glomap_mode
      # 'climatology'; -upd: updating ancillaries and lowest_order_aero_flag; -mg: a multigrid chain with ancillary orography
      # (make_glob_cases.sh; no Fortran reference generated yet, so they are skipped until there is one)
      "gungho_model|atm_glob_gal10_dump_ancil_caero|atm/glob-gal10-dump-ancil-caero|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_caero_nodust|atm/glob-gal10-dump-ancil-caero-nodust|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_caero_upd|atm/glob-gal10-dump-ancil-caero-upd|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_caero_mg|atm/glob-gal10-dump-ancil-caero-mg|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_caero_mpi6|atm/glob-gal10-dump-ancil-caero-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_caero_nodust_mpi6|atm/glob-gal10-dump-ancil-caero-nodust-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_caero_upd_mpi6|atm/glob-gal10-dump-ancil-caero-upd-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_caero_mg_mpi6|atm/glob-gal10-dump-ancil-caero-mg-mpi6|6|1|--program-name=lfric_atm --reference-order"
      # the GLOMAP and RADAER diagnostics (lfric_aero.nc, 4ts averages): glomap_aerosol_alg and aerosol_ukca_alg, the condensation nuclei, the
      # modal optical depths and the tropopause level, with dust_and_clim, ukca and the aerosol mesh (no Fortran reference yet: skipped)
      "gungho_model|atm_glob_gal10_dump_ancil_aero_out|atm/glob-gal10-dump-ancil-aero-out|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_clim_aero_out|atm/glob-gal10-dump-ancil-clim-aero-out|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_caero_aero_out|atm/glob-gal10-dump-ancil-caero-aero-out|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_caero_nodust_aero_out|atm/glob-gal10-dump-ancil-caero-nodust-aero-out|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_aero_out_mpi6|atm/glob-gal10-dump-ancil-aero-out-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_clim_aero_out_mpi6|atm/glob-gal10-dump-ancil-clim-aero-out-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_caero_aero_out_mpi6|atm/glob-gal10-dump-ancil-caero-aero-out-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_caero_nodust_aero_out_mpi6|atm/glob-gal10-dump-ancil-caero-nodust-aero-out-mpi6|6|1|--program-name=lfric_atm --reference-order"
      # the suite's plain diagnostics that the port writes (lfric_fields.nc, 4ts averages; no Fortran reference yet: skipped)
      "gungho_model|atm_glob_gal10_dump_ancil_fields_out|atm/glob-gal10-dump-ancil-fields-out|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_clim_fields_out|atm/glob-gal10-dump-ancil-clim-fields-out|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_strattrop_fields_out|atm/glob-gal10-dump-strattrop-fields-out|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_fields_out_mpi6|atm/glob-gal10-dump-ancil-fields-out-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_clim_fields_out_mpi6|atm/glob-gal10-dump-ancil-clim-fields-out-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_strattrop_fields_out_mpi6|atm/glob-gal10-dump-strattrop-fields-out-mpi6|6|1|--program-name=lfric_atm --reference-order"
      # the optional outputs of the physics kernels, a file for each group (no Fortran reference yet: skipped)
      "gungho_model|atm_glob_gal10_dump_ancil_opt_out|atm/glob-gal10-dump-ancil-opt-out|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_opt_out_mpi6|atm/glob-gal10-dump-ancil-opt-out-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_plev_opt_out|atm/glob-gal10-dump-ancil-plev-opt-out|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_plev_opt_out_mpi6|atm/glob-gal10-dump-ancil-plev-opt-out-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_plevclim_opt_out|atm/glob-gal10-dump-ancil-plevclim-opt-out|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_plevclim_opt_out_mpi6|atm/glob-gal10-dump-ancil-plevclim-opt-out-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_murk_casim_opt_out|atm/glob-gal10-dump-ancil-murk-casim-opt-out|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_coma9_opt_out|atm/glob-coma9-opt-out|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_scm_llcs_opt_out|atm/scm-llcs-opt-out|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_lam_3dte_seuk_opt_out|atm/lam-3dte-seuk-opt-out|1|1|--program-name=lfric_atm --reference-order"
      # glomap_mode 'climatology' on the model's own mesh (nwp_gc6 and the RAL tasks; no Fortran reference yet: skipped)
      "gungho_model|atm_glob_gal10_dump_ancil_nodust|atm/glob-gal10-dump-ancil-nodust|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_nodust_upd|atm/glob-gal10-dump-ancil-nodust-upd|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_nodust_casim|atm/glob-gal10-dump-ancil-nodust-casim|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_nodust_ckpt_w2|atm/glob-gal10-dump-ancil-nodust-ckpt-w2|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_nodust_ckpt_w3|atm/glob-gal10-dump-ancil-nodust-ckpt-w3|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_nodust_ckpt_r2|atm/glob-gal10-dump-ancil-nodust-ckpt-r2|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_nodust_ckpt_r3|atm/glob-gal10-dump-ancil-nodust-ckpt-r3|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_nodust_aero_out|atm/glob-gal10-dump-ancil-nodust-aero-out|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_nodust_mpi6|atm/glob-gal10-dump-ancil-nodust-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_nodust_upd_mpi6|atm/glob-gal10-dump-ancil-nodust-upd-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_nodust_casim_mpi6|atm/glob-gal10-dump-ancil-nodust-casim-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_nodust_ckpt_w2_mpi6|atm/glob-gal10-dump-ancil-nodust-ckpt-w2-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_nodust_ckpt_w3_mpi6|atm/glob-gal10-dump-ancil-nodust-ckpt-w3-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_nodust_ckpt_r2_mpi6|atm/glob-gal10-dump-ancil-nodust-ckpt-r2-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_nodust_ckpt_r3_mpi6|atm/glob-gal10-dump-ancil-nodust-ckpt-r3-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_ancil_nodust_aero_out_mpi6|atm/glob-gal10-dump-ancil-nodust-aero-out-mpi6|6|1|--program-name=lfric_atm --reference-order"
      # a deep atmosphere from the start dump, without and with regrav_interp; ancil_option 'start_dump'; panels shared unevenly by 30 ranks
      "gungho_model|atm_glob_gal10_dump_regrav_off|atm/glob-gal10-dump-regrav-off|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_regrav|atm/glob-gal10-dump-regrav|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_sd|atm/glob-gal10-dump-sd|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_nonuniform_np30|atm/glob-gal10-nonuniform-np30|30|1|--program-name=lfric_atm --reference-order"
      # checkpoints of the HoC boundary layer, of a run with random parameters and of the radiatively active gases, and the restarts from them
      "gungho_model|atm_lam_3dte_seuk_ckpt_w3|atm/lam-3dte-seuk-ckpt-w3|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_lam_3dte_seuk_ckpt_r3|atm/lam-3dte-seuk-ckpt-r3|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_lam_ral4_ens_seuk_ckpt_w3|atm/lam-ral4_ens-seuk-ckpt-w3|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_lam_ral4_ens_seuk_ckpt_r3|atm/lam-ral4_ens-seuk-ckpt-r3|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_scm_hd209458b_ckpt_w3|atm/scm-hd209458b-ckpt-w3|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_scm_hd209458b_ckpt_r3|atm/scm-hd209458b-ckpt-r3|1|1|--program-name=lfric_atm --reference-order"
      # a single column with its diagnostics (the planar mesh in XIOS). Not on 4 ranks, one a column: the Fortran stops in its first halo exchange
      "gungho_model|atm_scm_gal10_bomex_out|atm/scm-gal10_bomex-out|1|1|--program-name=lfric_atm --reference-order"
      # the wind on the cell faces, the Exner pressure, the surface altitude and the sea surface temperature from the start dump, as the regional
      # tasks take them (stand-ins): with coordinates of order 1 (-co1), with a multigrid chain (-mg), and restarted (the surface altitude is read
      # from the dump again). Then ral4-seuk_MG itself on a stand-in dump, ancillaries and boundary file, on 1 rank and on 8 with 2 threads.
      "gungho_model|atm_glob_gal10_dump_fields|atm/glob-gal10-dump-fields|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_fields_mpi6|atm/glob-gal10-dump-fields-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_fields_co1|atm/glob-gal10-dump-fields-co1|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_fields_co1_mpi6|atm/glob-gal10-dump-fields-co1-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_fields_mg|atm/glob-gal10-dump-fields-mg|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_fields_mg_mpi6|atm/glob-gal10-dump-fields-mg-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_fields_ckpt_w2|atm/glob-gal10-dump-fields-ckpt-w2|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_fields_ckpt_w2_mpi6|atm/glob-gal10-dump-fields-ckpt-w2-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_fields_ckpt_r2|atm/glob-gal10-dump-fields-ckpt-r2|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_dump_fields_ckpt_r2_mpi6|atm/glob-gal10-dump-fields-ckpt-r2-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_lam_ral4_dump_seuk|atm/lam-ral4-dump-seuk|1|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_lam_ral4_dump_2T_seuk|atm/lam-ral4-dump-2T-seuk|8|2|--program-name=lfric_atm --reference-order"
      # nudging on 6 ranks (the Fortran: lfric_atm.xios-par; the reference file is the NetCDF-4 copy of the stand-in)
      "gungho_model|atm_glob_gal10_nudge_newtonian_mpi6|atm/glob-gal10-nudge-newtonian-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_nudge_spectral_mpi6|atm/glob-gal10-nudge-spectral-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_nudge_newtonian_coarse_mpi6|atm/glob-gal10-nudge-newtonian-coarse-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_nudge_spectral_coarse_mpi6|atm/glob-gal10-nudge-spectral-coarse-mpi6|6|1|--program-name=lfric_atm --reference-order"
      # the coarse-nudging variants (orography, ratios 3 and 2) on 6 ranks, one panel each
      "gungho_model|atm_glob_gal10_nudge_newtonian_coarse_orog_mpi6|atm/glob-gal10-nudge-newtonian-coarse-orog-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_nudge_newtonian_coarse_r3_mpi6|atm/glob-gal10-nudge-newtonian-coarse-r3-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_nudge_newtonian_coarse_r2_mpi6|atm/glob-gal10-nudge-newtonian-coarse-r2-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_nudge_spectral_coarse_orog_mpi6|atm/glob-gal10-nudge-spectral-coarse-orog-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_nudge_spectral_coarse_r3_mpi6|atm/glob-gal10-nudge-spectral-coarse-r3-mpi6|6|1|--program-name=lfric_atm --reference-order"
      "gungho_model|atm_glob_gal10_nudge_spectral_coarse_r2_mpi6|atm/glob-gal10-nudge-spectral-coarse-r2-mpi6|6|1|--program-name=lfric_atm --reference-order"
      # rce on BiP64x64-1500x1500: native W2 wind transport with vertical SL, Leonard term, blended 1D/3D
      # mixing with bl_mix_w, outer Smagorinsky, McCaul lightning, bimodal cloud with CASIM
      "gungho_model|atm_bip_rce|atm/bip-rce|4|1|--program-name=lfric_atm --reference-order"
      # comp_tran_ref_3d_l120 on BiP64x64-1500x1500: 120 levels, f-plane Coriolis, SOCRATES radiation with
      # liquid_and_ice cloud, geostrophic and vertical advection forcing, native W2 wind transport
      "gungho_model|atm_bip_comp_tran_3d|atm/bip-comp-tran-3d|4|1|--program-name=lfric_atm --reference-order")
    string(REPLACE "|" ";" case_parts "${case}")
    list(GET case_parts 0 case_program)
    list(GET case_parts 1 case_name)
    list(GET case_parts 2 case_dir)
    list(GET case_parts 3 case_ranks)
    list(GET case_parts 4 case_threads)
    list(GET case_parts 5 case_flag)
    set(case_reference "${reference_root}/${case_dir}")
    set(case_checksum_name "${case_program}")
    if(case_flag MATCHES "--program-name=([A-Za-z0-9_]+)")
      set(case_checksum_name "${CMAKE_MATCH_1}")
    endif()
    if(NOT EXISTS "${case_reference}/${case_checksum_name}-checksums.txt")
      message(STATUS "No Fortran reference in ${case_dir}: skipping regression_${case_name}")
      continue()
    endif()
    if(case_ranks GREATER 10 AND (Kokkos_ENABLE_CUDA OR "CUDA" IN_LIST Kokkos_DEVICES))
      message(STATUS "regression_${case_name}: ${case_ranks} processes do not fit on one GPU, a test of the host build only")
      continue()
    endif()
    # References made with the 64-bit-solver Fortran (a file rsolver64 in the
    # directory) are compared only by a port built the same way, and the
    # others only by the default 32-bit build.
    if(EXISTS "${case_reference}/rsolver64")
      if(NOT LFRIC_R_SOLVER_PRECISION_64)
        continue()
      endif()
    elseif(LFRIC_R_SOLVER_PRECISION_64)
      continue()
    endif()
    add_test(NAME regression_${case_name}
      COMMAND ${CMAKE_COMMAND}
        -DEXE=$<TARGET_FILE:${case_program}>
        -DPROGRAM=${case_program}
        -DREFERENCE_DIR=${case_reference}
        -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/regression_${case_name}
        -DRANKS=${case_ranks}
        -DTHREADS=${case_threads}
        -DFLAG=${case_flag}
        -DHAVE_XIOS=${lfric_have_xios}
        -DMPIEXEC=${MPIEXEC_EXECUTABLE}
        -DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}
        -DPYTHON=${Python3_EXECUTABLE}
        -DCOMPARE=${PROJECT_SOURCE_DIR}/compare.py
        -DCOMPARE_NC_BITS=$<TARGET_FILE:compare_nc_bits>
        -DMEMORY_CAP_MB=${lfric_memory_cap_mb}
        -DSYSTEMD_RUN=${LFRIC_SYSTEMD_RUN}
        -DGNU_TIME=${LFRIC_GNU_TIME}
        -P ${CMAKE_CURRENT_SOURCE_DIR}/run_regression.cmake)
    set_tests_properties(regression_${case_name} PROPERTIES PROCESSORS ${case_ranks})
    if(case_name MATCHES "_(opt|fields|aero|bomex)_out")  # (diagnostics refused until they have been compared: unverified_diagnostics.inc, conv_gr.cpp)
      set_tests_properties(regression_${case_name} PROPERTIES ENVIRONMENT "LFRIC_UNVERIFIED=1")
    endif()
    set_tests_properties(regression_${case_name} PROPERTIES SKIP_REGULAR_EXPRESSION "SKIPPED: ")  # (input or XIOS missing: run_regression.cmake)
    lfric_test_memory(regression_${case_name})
  endforeach()
else()
  message(STATUS "No Fortran reference run found: regression tests disabled")
endif()

# Physics kernels against calls captured from the Fortran lfric_atm
# (reference/kcap, reference/scripts/capture_atm.sh): for every ported kernel
# file interfaces/*/kernel/<kernel>.cpp and every case below whose capture
# directory holds calls of that kernel, a test kcap_<kernel>_<case>.
set(LFRIC_KCAP_ROOT "${PROJECT_SOURCE_DIR}/reference/atm"
    CACHE PATH "Directory of the lfric_atm reference runs with kcap/ captures")
set(LFRIC_KCAP_CASES scm-bomex scm-bomex-rand scm-gal10_bomex scm-rad_gas
    CACHE STRING "lfric_atm cases whose captures the kernel tests use (a case joins once all its kernels pass)" FORCE)
# Bit-for-bit comparison of the data of two NetCDF files (run_regression.cmake, for the COSP output file)
add_executable(compare_nc_bits compare_nc_bits.cpp)
target_link_libraries(compare_nc_bits PRIVATE lfric_netcdf)
add_executable(kcap_tests kcap_main.cpp ${LFRIC_PHYSICS_OBJECTS})
target_link_libraries(kcap_tests PRIVATE lfric_physics lfric)
file(GLOB kcap_kernel_files CONFIGURE_DEPENDS ${PROJECT_SOURCE_DIR}/interfaces/*/kernel/*.cpp)
foreach(case IN LISTS LFRIC_KCAP_CASES)
  set(dir "${LFRIC_KCAP_ROOT}/${case}")
  if(NOT EXISTS "${dir}/kcap")
    message(STATUS "No captures in ${dir}/kcap: its physics kernel tests are skipped")
    continue()
  endif()
  string(REGEX REPLACE "^scm-" "" short "${case}")
  foreach(f IN LISTS kcap_kernel_files)
    get_filename_component(k "${f}" NAME_WE)
    file(GLOB calls "${dir}/kcap/${k}[_.][0-9]*_in.bin")
    if(calls)
      add_test(NAME kcap_${k}_${short}
        COMMAND kcap_tests --dir ${dir}/kcap --config ${dir}/configuration.nml --kernel ${k}
        WORKING_DIRECTORY ${dir})
    endif()
  endforeach()
endforeach()

# The surface and gravity-wave kernels with a device version, on captures with real coasts (land beside sea, so columns that take
# different paths), the half-land globe, open sea, snow, desert, sea ice and urban tiles. In a CUDA build they run on the device with
# LFRIC_SURFACE_DEVICE=1, LFRIC_SURFACE_IMP_DEVICE=1, LFRIC_SURFACE_EXTRA_DEVICE=1, LFRIC_OROGRAPHIC_DEVICE=1, LFRIC_SPECTRAL_DEVICE=1.
set(lfric_kcap_surface "")
foreach(case glob-gal10-dump-ancil-murk glob-gal10 glob-aqua scm-gal10_snow scm-gal10_sahara scm-gal10_seaice scm-ral4_moruses scm-ral4_urban2t)
  foreach(k jules_exp jules_imp jules_extra)
    list(APPEND lfric_kcap_surface "${k}|${case}")
  endforeach()
endforeach()
foreach(case glob-gal10-dump-ancil-murk glob-gal10)
  list(APPEND lfric_kcap_surface "orographic_drag|${case}" "spectral_gwd|${case}")
endforeach()

# Explicit regressions for kernels on cases not in LFRIC_KCAP_CASES (so the
# newly-ported kernels are locked in and can't silently regress).
foreach(kc ${lfric_kcap_surface} "conv_ll|scm-llcs"
           "process_urban|scm-ral4_moruses" "process_urban|scm-ral4_urban2t"
           "casim_ice_act|scm-ral4_moruses" "casim_ice_act|scm-ral4_urban2t"
           "casim_activate|scm-ral4_moruses" "casim_activate|scm-ral4_urban2t"
           "lsp_precfrac_checks|scm-coma9_bomex" "lsp_precfrac_checks|scm-comorph_dev_bomex"
           "casim|glob-gal10-casim-ukca" "casim_arg_act|glob-gal10-casim-ukca"
           "casim_conv_inc|glob-gal10-casim-ukca"
           "spectral_2_cs|glob-gal10-stph" "spt_convection_cfl_limit_cap|glob-gal10-stph" "spt_levels_cap|glob-gal10-stph"
           "spt_orog_cap|glob-gal10-stph" "spt_saturation_cap|glob-gal10-stph" "spt_moisture_conservation|glob-gal10-stph"
           "skeb_conv_disp|glob-gal10-stph" "skeb_vort_div|glob-gal10-stph" "skeb_biharm_diss|glob-gal10-stph"
           "enforce_crit|glob-gal10-stph" "skeb_durot|glob-gal10-stph" "skeb_dudiv|glob-gal10-stph"
           "skeb_levels_cap|glob-gal10-stph"
           "tracer_mix|glob-gal10-dump-ancil-murk" "mphys|glob-gal10-dump-ancil-murk"
           # the boundary-layer and surface kernels with a device version: whole globes (cells that share faces), sea ice,
           # snow, the bimodal cloud scheme and the urban tiles (sw_rad_tile's host path)
           "bl_exp|glob-gal10" "bl_exp_du|glob-gal10" "bl_imp|glob-gal10" "bl_imp_du|glob-gal10" "bl_imp2|glob-gal10"
           "bl_exp_du|glob-aqua" "bl_imp_du|glob-aqua" "bl_imp2|scm-ral4_constrain" "bl_imp2|scm-gal10_seaice"
           "sw_rad_tile|glob-gal10" "sw_rad_tile|glob-aqua" "sw_rad_tile|scm-gal10_toga" "sw_rad_tile|scm-gal10_seaice"
           "sw_rad_tile|scm-gal10_snow" "sw_rad_tile|scm-ral4_constrain" "sw_rad_tile|scm-ral4_urban2t"
           "sw_rad_tile|scm-ral4_moruses"
           # captures still to be made: reference/scripts/capture_bl_surface.sh (the Smith scheme, l_albedo_obs)
           "bl_imp2|lam-3dte-seuk" "bl_imp_du|lam-3dte-seuk" "bl_exp_du|lam-3dte-seuk"
           "sw_rad_tile|glob-gal10-dump-ancil-clim")
  string(REPLACE "|" ";" parts "${kc}")
  list(GET parts 0 k)
  list(GET parts 1 case)
  set(dir "${LFRIC_KCAP_ROOT}/${case}")
  if(NOT EXISTS "${dir}/kcap")
    message(STATUS "No captures in ${dir}/kcap: kcap_${k} on ${case} is skipped")
    continue()
  endif()
  string(REGEX REPLACE "^scm-" "" short "${case}")
  string(REPLACE "-" "_" short "${short}")
  add_test(NAME kcap_${k}_${short}
    COMMAND kcap_tests --dir ${dir}/kcap --config ${dir}/configuration.nml --kernel ${k}
    WORKING_DIRECTORY ${dir})
endforeach()

# The device kernels' arena (support/dev_column.hpp) on emulated lanes that allocate differently: no lane may see another's writes.
# Host builds only (it stands in for the CUDA names); no input data, seconds.
if(NOT Kokkos_ENABLE_CUDA)
  find_package(Threads REQUIRED)
  add_executable(dev_column_lanes dev_column_lanes.cpp)
  target_link_libraries(dev_column_lanes PRIVATE lfric Threads::Threads)
  add_test(NAME dev_column_lanes COMMAND dev_column_lanes)
endif()

# Fields that stay on the device (LFRIC_RESIDENT, support/resident.hpp): the bookkeeping and its check. No input data, a second.
# Whole runs are checked by setting LFRIC_RESIDENT=check for the regression_atm_* tests, in a CPU build too.
add_executable(resident_check resident_check.cpp ${LFRIC_PHYSICS_OBJECTS})
target_link_libraries(resident_check PRIVATE lfric_physics lfric)
add_test(NAME resident_check COMMAND resident_check)
add_test(NAME resident_off COMMAND resident_check off)
add_test(NAME resident_thread COMMAND resident_check thread)
set_tests_properties(resident_thread PROPERTIES PASS_REGULAR_EXPRESSION "LFRIC_RESIDENT=check: field victim: marked current on both sides")

# Kernel headers reach libm only through psy:: / lfric::dlibm (the ported glibc routines on a CUDA device).
add_test(NAME lint_device_libm COMMAND ${PROJECT_SOURCE_DIR}/tools/check_device_libm.sh ${PROJECT_SOURCE_DIR} ${LFRIC_CORE_DIR})

# Kernels with column arrays declare the scratch they take (lfric_core infrastructure/column_scratch.hpp), in every build.
add_test(NAME lint_column_scratch COMMAND ${PROJECT_SOURCE_DIR}/tools/check_column_scratch.py ${PROJECT_SOURCE_DIR} ${LFRIC_CORE_DIR})

# The opt-in device path of the radiation (socrates/rad_device.hpp) against the same captures: kcap_<lw|sw>_<case>_rad_device.
# Without CUDA its kernels run on the host's threads, so these tests need no GPU; in a CUDA build they run on the GPU, and
# ..._rad_device_host runs the same kernels on the host there. LFRIC_RAD_DEVICE_REQUIRE: a fall-back to the host code fails.
# ..._rad_device_hostsum leaves the sums over the k-terms to the host's augment_radiance (LFRIC_RAD_DEVICE_SUMS=host), and
# ..._rad_device_hostgas the interpolation of the gases' k-tables to radiance_calc (LFRIC_RAD_DEVICE_GAS=host).
# ..._rad_host is the host code on the cases that the lists above leave out, to compare with.
# gal10 and aqua: McICA; ral4: clear and cloudy regions (mix_column), and the lw_inc and sw_inc kernels.
foreach(case scm-rad_gas scm-gal10_toga glob-aqua glob-gal10 scm-ral4_constrain scm-ral4_moruses scm-ral4_urban2t)
  set(dir "${LFRIC_KCAP_ROOT}/${case}")
  string(REPLACE "-" "_" short "${case}")
  foreach(k lw sw lw_inc sw_inc)
    file(GLOB calls "${dir}/kcap/${k}_[0-9]*_in.bin")
    if(NOT calls)
      message(STATUS "No ${k} captures in ${dir}/kcap: no rad_device test")
      continue()
    endif()
    set(run kcap_tests --dir ${dir}/kcap --config ${dir}/configuration.nml --kernel ${k})
    if(NOT case IN_LIST LFRIC_KCAP_CASES)
      add_test(NAME kcap_${k}_${short}_rad_host COMMAND ${run} WORKING_DIRECTORY ${dir})
    endif()
    add_test(NAME kcap_${k}_${short}_rad_device COMMAND ${run} WORKING_DIRECTORY ${dir})
    set_tests_properties(kcap_${k}_${short}_rad_device PROPERTIES ENVIRONMENT "LFRIC_RAD_DEVICE=1;LFRIC_RAD_DEVICE_REQUIRE=1")
    add_test(NAME kcap_${k}_${short}_rad_device_hostsum COMMAND ${run} WORKING_DIRECTORY ${dir})
    set_tests_properties(kcap_${k}_${short}_rad_device_hostsum PROPERTIES
      ENVIRONMENT "LFRIC_RAD_DEVICE=1;LFRIC_RAD_DEVICE_REQUIRE=1;LFRIC_RAD_DEVICE_SUMS=host")
    add_test(NAME kcap_${k}_${short}_rad_device_hostgas COMMAND ${run} WORKING_DIRECTORY ${dir})
    set_tests_properties(kcap_${k}_${short}_rad_device_hostgas PROPERTIES
      ENVIRONMENT "LFRIC_RAD_DEVICE=1;LFRIC_RAD_DEVICE_REQUIRE=1;LFRIC_RAD_DEVICE_GAS=host")
    if(Kokkos_ENABLE_CUDA OR "CUDA" IN_LIST Kokkos_DEVICES)
      add_test(NAME kcap_${k}_${short}_rad_device_host COMMAND ${run} WORKING_DIRECTORY ${dir})
      set_tests_properties(kcap_${k}_${short}_rad_device_host PROPERTIES ENVIRONMENT "LFRIC_RAD_DEVICE=host;LFRIC_RAD_DEVICE_REQUIRE=1")
    endif()
  endforeach()
endforeach()

# The kernels of that path one by one, and the path as a whole, against the host routines they replace, on made-up inputs: no
# reference data, a few seconds. In a CUDA build they run on the host's threads and on the GPU.
add_executable(rad_device_tests main.cpp test_rad_device.cpp ${LFRIC_PHYSICS_OBJECTS})
target_link_libraries(rad_device_tests PRIVATE lfric_physics lfric Catch2::Catch2)
add_test(NAME unit_rad_device COMMAND rad_device_tests)
add_test(NAME unit_rad_device_hostsum COMMAND rad_device_tests "rad_device: radiance_calc*,rad_device: a segment*")
set_tests_properties(unit_rad_device_hostsum PROPERTIES ENVIRONMENT "LFRIC_RAD_DEVICE_SUMS=host")
add_test(NAME unit_rad_device_hostgas COMMAND rad_device_tests "rad_device: radiance_calc*,rad_device: a segment*")
set_tests_properties(unit_rad_device_hostgas PROPERTIES ENVIRONMENT "LFRIC_RAD_DEVICE_GAS=host")

# The generated parts of that path are up to date, and its device code names nothing that would not run on the device.
find_package(Python3 COMPONENTS Interpreter)
if(Python3_FOUND)
  add_test(NAME lint_rad_device COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/gen_rad_device.py --check)
  # The kernels and the host routines give the same expressions of their inputs (read from the sources, about a minute).
  add_test(NAME lint_rad_kernels COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/check_rad_kernels.py)
  set_tests_properties(lint_rad_device lint_rad_kernels PROPERTIES ENVIRONMENT "LFRIC_SOCRATES_DIR=${LFRIC_SOCRATES_DIR}")
endif()
