# Tests pending on the local machine

The cloud container has 4 cores, so the multi-rank and threaded regression tests there are starved or time
out. Run what is listed here on the local machine (8 cores / 16 threads), and delete each entry once it passes.

All commands are run from the build directory after a full build (`port/build/xios` in the cloud,
`port/build/thr` on the local machine).

## Pending

Nothing. Everything listed after the merges of 2026-12-09 was run on the local machine that evening and passed
(JOURNAL, "2026-12-09 (evening, local)").

## What a cloud session cannot check

- The `kcap_*` tests: the captures (`reference/atm/<case>/kcap`) exist only on the local machine.
- `ctest --preset release-rsolver64` (build `port/build/rsolver64`): the `straka_200m-alt1` cases, the only
  regressions that run `polyh_wtheta_koren` and the split method-of-lines path.
- The registered `regression_atm_glob_*_mpi6` tests run one thread per rank. To run the threaded physics on
  several ranks, run `tests/run_regression.cmake` by hand with `-DRANKS=6 -DTHREADS=2` (the command line is
  `ctest -N -V -R regression_atm_glob_gal10_mpi6`).

## Known cloud-only failures

These pass locally:

- 7 atm SCM tests: gal10_comp_tran_ref, gal10_gabls4, gal10_toga, coma9_toga, comorph_dev_toga, gal10_snow,
  ral4_constrain.
- 5 gm_moist_metoffice tests.
- 4 `alt2` tests on 6 ranks: `regression_gm_solid_body_rotation_alt2_mpi_6_ranks`,
  `regression_gm_baroclinic_alt2_c24_mg_op_prepartitioned_mpi_6_ranks`,
  `regression_gm_baroclinic_alt2_mpi_6_ranks_4_threads`,
  `regression_gm_solid_body_rotation_alt2_c24_mg_op_prepartitioned_6_ranks_4_threads`. In the cloud the first
  two failed identically with and without the change under test.
