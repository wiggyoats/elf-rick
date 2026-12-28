# Runs an app (PROGRAM) in a scratch directory and compares it with the
# Fortran reference run on the same number of MPI processes. Invoked by CTest.
# Restart cases list the checkpoint files they read (restart_in.txt, one per line) from the reference directory; the
# checkpoints are large and git-ignored, so a case without them is skipped.
if(EXISTS "${REFERENCE_DIR}/restart_in.txt")
  file(STRINGS "${REFERENCE_DIR}/restart_in.txt" restart_inputs REGEX "^[^#]")
  foreach(f IN LISTS restart_inputs)
    if(NOT EXISTS "${REFERENCE_DIR}/${f}")
      message("SKIPPED: the checkpoint ${f} is not in ${REFERENCE_DIR}")
      return()
    endif()
  endforeach()
endif()
file(REMOVE_RECURSE "${WORK_DIR}")
file(MAKE_DIRECTORY "${WORK_DIR}")
file(GLOB mesh_files "${REFERENCE_DIR}/mesh_*.nc")
file(COPY "${REFERENCE_DIR}/configuration.nml" ${mesh_files} DESTINATION "${WORK_DIR}")
foreach(f IN LISTS restart_inputs)
  file(COPY "${REFERENCE_DIR}/${f}" DESTINATION "${WORK_DIR}")
endforeach()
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

# Cases that read ancillaries include the suite's file_def_ancil_*.xml as ../../src/lfric_apps/... (relative to the case
# directory in reference/atm); from the work directory that is <build>/src.
get_filename_component(build_dir "${work_parent}" DIRECTORY)
if(xml_files AND EXISTS "${REFERENCE_DIR}/../../src/lfric_apps" AND NOT EXISTS "${build_dir}/src")
  get_filename_component(src_real "${REFERENCE_DIR}/../../src" REALPATH)
  file(CREATE_LINK "${src_real}" "${build_dir}/src" SYMBOLIC)
endif()

# SOCRATES spectral files (radiation cases), and RADAER's look-up tables (lut) and precalculated data (precalc)
foreach(data_link spec lut precalc dump ancil fastj lbc iau nudging)
  if(EXISTS "${REFERENCE_DIR}/${data_link}")
    get_filename_component(data_real "${REFERENCE_DIR}/${data_link}" REALPATH)
    file(CREATE_LINK "${data_real}" "${WORK_DIR}/${data_link}" SYMBOLIC)
  endif()
endforeach()


# What this machine lacks of the case's input. Some of it is not in git: SOCRATES's spectral files, Met Office data that is
# not public, and the stand-in files that reference/scripts makes. A run that stops for want of it is skipped, not failed
# (below); where the input is present, or the run gets by without it, nothing changes.
set(missing_input "")
file(READ "${REFERENCE_DIR}/configuration.nml" configuration)
foreach(data_link spec lut precalc dump ancil fastj lbc iau nudging)
  if(IS_SYMLINK "${REFERENCE_DIR}/${data_link}" AND NOT EXISTS "${REFERENCE_DIR}/${data_link}")
    list(APPEND missing_input "${data_link}")  # (a committed link whose target is not here)
  elseif(data_link MATCHES "^(ancil|lbc|iau|nudging)$" AND NOT EXISTS "${REFERENCE_DIR}/${data_link}"
         AND configuration MATCHES "(_directory *= *'${data_link}'|'${data_link}/)")
    list(APPEND missing_input "${data_link}")  # (a git-ignored directory of stand-in files)
  endif()
endforeach()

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
  # (the rank in the name is as wide as the highest rank: PET0 on up to 10 processes, PET00 on more)
  math(EXPR highest_rank "${RANKS} - 1")
  string(LENGTH "${highest_rank}" rank_width)
  string(REPEAT "0" ${rank_width} rank_zero)
  set(reference_log "${REFERENCE_DIR}/PET${rank_zero}.${checksum_name}.Log")
  set(port_log "${WORK_DIR}/PET${rank_zero}.${checksum_name}.Log")
endif()

# Memory: GNU time records the peak of the largest process (MEMORY_PEAK_FILE, megabytes for all the
# processes: that peak times RANKS), which tests/record_test_memory.py gathers into tests/test_memory.txt for
# ctest's scheduling. A systemd scope caps the run at MEMORY_CAP_MB, so a run whose memory runs away is stopped
# instead of the kernel's out-of-memory killer taking the desktop.
set(wrapper "")
if(MEMORY_CAP_MB AND SYSTEMD_RUN)
  list(APPEND wrapper "${SYSTEMD_RUN}" --user --scope --quiet -p "MemoryMax=${MEMORY_CAP_MB}M" -p "MemorySwapMax=0")
endif()
if(GNU_TIME)
  list(APPEND wrapper "${GNU_TIME}" -f "%M" -o "${WORK_DIR}/maxrss_kb")
endif()

separate_arguments(flag_list UNIX_COMMAND "${FLAG}")
execute_process(
  COMMAND ${wrapper} ${launcher} "${EXE}" configuration.nml ${flag_list}
  WORKING_DIRECTORY "${WORK_DIR}"
  OUTPUT_FILE "${WORK_DIR}/run.log"
  ERROR_FILE "${WORK_DIR}/run.err"
  RESULT_VARIABLE run_result)
if(GNU_TIME AND EXISTS "${WORK_DIR}/maxrss_kb")
  file(STRINGS "${WORK_DIR}/maxrss_kb" maxrss_lines REGEX "^[0-9]+$")
  if(maxrss_lines)
    list(GET maxrss_lines -1 maxrss_kb)
    math(EXPR peak_mb "(${maxrss_kb} * ${RANKS} + 1023) / 1024")
    file(WRITE "${WORK_DIR}/peak_memory_mb" "${peak_mb}\n")
    message("Peak memory: ${peak_mb} MB (${RANKS} x ${maxrss_kb} kB)")
  endif()
endif()
if(NOT run_result EQUAL 0)
  if(run_result EQUAL 137 OR run_result EQUAL 143 OR run_result MATCHES "Killed|Terminated")
    message(FATAL_ERROR "${PROGRAM} was killed (${run_result}): over its memory cap of ${MEMORY_CAP_MB} MB?")
  endif()
  file(READ "${WORK_DIR}/run.err" err)
  if(NOT HAVE_XIOS AND configuration MATCHES "use_xios_io *= *\\.true\\.")
    message("SKIPPED: the case writes or reads files through XIOS, and this build has none (LFRIC_XIOS_DIR)")
    return()
  endif()
  if(missing_input)
    string(REPLACE ";" ", " missing_input "${missing_input}")
    message("SKIPPED: input that is not in the repository is missing: ${missing_input} (TESTING.md, \"What a fresh clone runs\"). The run stopped with: ${err}")
    return()
  endif()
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

# Output files compared bitwise (nc_bits_args.txt of the reference: a line "FILE.nc ARGS" for each, the arguments of
# compare_nc_bits): the header by compare_nc.sh -h, the data bit for bit (NaN patterns included, which ncdump's text hides).
if(EXISTS "${REFERENCE_DIR}/nc_bits_args.txt")
  get_filename_component(tools_dir "${COMPARE}" DIRECTORY)
  file(STRINGS "${REFERENCE_DIR}/nc_bits_args.txt" bits_lines REGEX "^[^#]")
  foreach(line IN LISTS bits_lines)
    separate_arguments(bits_args UNIX_COMMAND "${line}")
    list(POP_FRONT bits_args bits_file)
    if(NOT EXISTS "${REFERENCE_DIR}/${bits_file}")
      message(STATUS "No Fortran ${bits_file} in ${REFERENCE_DIR}: its comparison is skipped")
      continue()
    endif()
    if(NOT EXISTS "${WORK_DIR}/${bits_file}")
      message(FATAL_ERROR "The port wrote no ${bits_file}")
    endif()
    execute_process(
      COMMAND "${tools_dir}/compare_nc.sh" -h "${REFERENCE_DIR}/${bits_file}" "${WORK_DIR}/${bits_file}"
      RESULT_VARIABLE nc_result
      OUTPUT_VARIABLE nc_output)
    message("${bits_file} ${nc_output}")
    if(NOT nc_result EQUAL 0)
      message(FATAL_ERROR "Port ${bits_file} header differs from the Fortran reference")
    endif()
    execute_process(
      COMMAND "${COMPARE_NC_BITS}" "${REFERENCE_DIR}/${bits_file}" "${WORK_DIR}/${bits_file}" ${bits_args}
      RESULT_VARIABLE nc_result
      OUTPUT_VARIABLE nc_output)
    message("${bits_file} ${nc_output}")
    if(NOT nc_result EQUAL 0)
      message(FATAL_ERROR "Port ${bits_file} differs from the Fortran reference")
    endif()
  endforeach()
endif()
