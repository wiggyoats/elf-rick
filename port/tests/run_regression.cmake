# Runs an app (PROGRAM) in a scratch directory and compares it with the
# Fortran reference run on the same number of MPI processes. Invoked by CTest.
file(REMOVE_RECURSE "${WORK_DIR}")
file(MAKE_DIRECTORY "${WORK_DIR}")
file(GLOB mesh_files "${REFERENCE_DIR}/mesh_*.nc")
file(COPY "${REFERENCE_DIR}/configuration.nml" ${mesh_files} DESTINATION "${WORK_DIR}")
# Runs with XIOS output need LFRic's XML (iodef.xml, file_def_*.xml, metadata/).
file(GLOB xml_files "${REFERENCE_DIR}/*.xml")
if(xml_files)
  file(COPY ${xml_files} DESTINATION "${WORK_DIR}")
endif()
if(EXISTS "${REFERENCE_DIR}/metadata")
  file(COPY "${REFERENCE_DIR}/metadata" DESTINATION "${WORK_DIR}")
endif()
# lfric_atm cases share reference/atm/metadata; their iodef.xml refers to ../metadata.
get_filename_component(work_parent "${WORK_DIR}" DIRECTORY)
if(xml_files AND EXISTS "${REFERENCE_DIR}/../metadata" AND NOT EXISTS "${work_parent}/metadata")
  # Link to the real directory (reference/atm/metadata is itself a relative symlink).
  get_filename_component(metadata_real "${REFERENCE_DIR}/../metadata" REALPATH)
  file(REMOVE "${work_parent}/metadata")  # a dangling link from an earlier run
  file(CREATE_LINK "${metadata_real}" "${work_parent}/metadata" SYMBOLIC)
endif()

# SOCRATES spectral files (radiation cases)
if(EXISTS "${REFERENCE_DIR}/spec")
  get_filename_component(spec_real "${REFERENCE_DIR}/spec" REALPATH)
  file(CREATE_LINK "${spec_real}" "${WORK_DIR}/spec" SYMBOLIC)
endif()


# --program-name=NAME (lfric_atm cases) names the checksum file and the
# per-process logs as the Fortran program does.
set(checksum_name "${PROGRAM}")
if(FLAG MATCHES "--program-name=([A-Za-z0-9_]+)")
  set(checksum_name "${CMAKE_MATCH_1}")
endif()

set(ENV{OMP_NUM_THREADS} "${THREADS}")
set(ENV{OMP_PROC_BIND} "false")
if(RANKS EQUAL 1)
  # A single process logs to standard output, as the Fortran does.
  set(launcher "")
  set(reference_log "${REFERENCE_DIR}/fortran_run.log")
  set(port_log "${WORK_DIR}/run.log")
else()
  # Several processes each write PET<rank>.<program>.Log.
  set(launcher "${MPIEXEC}" "${MPIEXEC_NUMPROC_FLAG}" "${RANKS}")
  # Open MPI gives one slot per physical core (8 here); the rose-stem layouts
  # of some tests use more processes than that.
  if(RANKS GREATER 8)
    list(APPEND launcher "--oversubscribe")
  endif()
  # Open MPI binds rank r to core r. ctest runs several multi-process tests at once, and each then binds its
  # ranks to the same first cores, so they share those cores while the rest stay idle (a 5-rank, 2-thread test
  # took 565 s instead of 40 s beside another one). Unbound, the kernel spreads the processes.
  list(APPEND launcher "--bind-to" "none")
  set(reference_log "${REFERENCE_DIR}/PET0.${checksum_name}.Log")
  set(port_log "${WORK_DIR}/PET0.${checksum_name}.Log")
endif()

separate_arguments(flag_list UNIX_COMMAND "${FLAG}")
execute_process(
  COMMAND ${launcher} "${EXE}" configuration.nml ${flag_list}
  WORKING_DIRECTORY "${WORK_DIR}"
  OUTPUT_FILE "${WORK_DIR}/run.log"
  ERROR_FILE "${WORK_DIR}/run.err"
  RESULT_VARIABLE run_result)
if(NOT run_result EQUAL 0)
  file(READ "${WORK_DIR}/run.err" err)
  message(FATAL_ERROR "${PROGRAM} failed (${run_result}): ${err}")
endif()

execute_process(
  COMMAND "${PYTHON}" -I "${COMPARE}"
          "${reference_log}" "${REFERENCE_DIR}/${checksum_name}-checksums.txt"
          "${port_log}" "${WORK_DIR}/${checksum_name}-checksums.txt"
  RESULT_VARIABLE compare_result
  OUTPUT_VARIABLE compare_output)
message("${compare_output}")
if(NOT compare_result EQUAL 0)
  message(FATAL_ERROR "Port output differs from the Fortran reference")
endif()

# The diagnostics file, value for value.
if(EXISTS "${REFERENCE_DIR}/lfric_diag.nc")
  get_filename_component(tools_dir "${COMPARE}" DIRECTORY)
  execute_process(
    COMMAND "${tools_dir}/compare_nc.sh" "${REFERENCE_DIR}/lfric_diag.nc" "${WORK_DIR}/lfric_diag.nc"
    RESULT_VARIABLE nc_result
    OUTPUT_VARIABLE nc_output)
  message("${nc_output}")
  if(NOT nc_result EQUAL 0)
    message(FATAL_ERROR "Port diagnostics file differs from the Fortran reference")
  endif()
endif()
