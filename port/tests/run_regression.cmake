# Runs an app (PROGRAM) in a scratch directory and compares it with the
# Fortran reference run on the same number of MPI processes. Invoked by CTest.
file(REMOVE_RECURSE "${WORK_DIR}")
file(MAKE_DIRECTORY "${WORK_DIR}")
file(GLOB mesh_files "${REFERENCE_DIR}/mesh_*.nc")
file(COPY "${REFERENCE_DIR}/configuration.nml" ${mesh_files} DESTINATION "${WORK_DIR}")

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
  set(reference_log "${REFERENCE_DIR}/PET0.${PROGRAM}.Log")
  set(port_log "${WORK_DIR}/PET0.${PROGRAM}.Log")
endif()

execute_process(
  COMMAND ${launcher} "${EXE}" configuration.nml ${FLAG}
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
          "${reference_log}" "${REFERENCE_DIR}/${PROGRAM}-checksums.txt"
          "${port_log}" "${WORK_DIR}/${PROGRAM}-checksums.txt"
  RESULT_VARIABLE compare_result
  OUTPUT_VARIABLE compare_output)
message("${compare_output}")
if(NOT compare_result EQUAL 0)
  message(FATAL_ERROR "Port output differs from the Fortran reference")
endif()
