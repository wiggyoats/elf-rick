# Tests pending on the local machine

The cloud container has 4 cores, so the multi-rank and threaded regression tests there are starved or time
out. Run what is listed here on the local machine (8 cores / 16 threads), and delete each entry once it passes.

All commands are run from `port/build/xios` after a full build.

## Full suite after the merges of 2026-12-09

These commits went in without a complete run:

- `1021201`: merge of psy-invoke with the physics threading.
- The `agent-physics` merge (per-thread scratch allocator: `physics/scratch_alloc.hpp`, `ls_ppnc`, `ls_ppn`,
  `lsp_*`, `farray.hpp` A1..A4).

```
ctest -j4 --timeout 1500
```

Expected: everything passes, including all `kcap_*` tests. There are no kcap captures in the cloud, so no
`kcap_*` test has been run on the scratch-allocator change.

## Tests that did not complete in the cloud

- `regression_gm_planar_robert_moist_smagorinsky_100_steps_mpi_5`
  - Timed out after 1500 s, and again after 5400 s, while other jobs were loading the machine.
  - It takes about 38 s on the local machine.
  - If it is slow there too, check it at 1 and 2 threads, and sample the ranks with gdb to tell slow from stuck.
- `regression_gm_planar_robert_moist_lam_mpi_5_threads_2`
  - Timed out in the full suite.
  - Passed later on its own, in 957 s under load.
  - Confirm it on the local machine.
- `regression_gm_planar_straka_alt2_mpi_8_threads_2`: timed out once and was not rerun.
- `regression_atm_glob_aqua_mpi6` and `regression_atm_glob_gal10_mpi6`: not rerun after the scratch-allocator
  merge.

## After the agent-invoke merge (the four FACE `_bd` kernels through psy::invoke)

Unit tests and the single-rank cases passed in the cloud. These were not run to completion:

- `regression_gm_planar_force_profile_column_mpi_2`
- `regression_gm_planar_geostrophic_column_mpi_2_threads_2`
- `regression_gm_planar_relax_profile_column_mpi_2`
- `regression_gm_planar_robert_moist_lam_mpi_5` (and `_threads_2`, above)
- `regression_gm_planar_robert_moist_smagorinsky_300_levels_mpi_10`
- `regression_gm_planar_straka_alt2_mpi_8` (and `_threads_2`, above)

Four `alt2` 6-rank tests failed in the cloud:

- `regression_gm_solid_body_rotation_alt2_mpi_6_ranks`
- `regression_gm_baroclinic_alt2_c24_mg_op_prepartitioned_mpi_6_ranks`
- `regression_gm_baroclinic_alt2_mpi_6_ranks_4_threads`
- `regression_gm_solid_body_rotation_alt2_c24_mg_op_prepartitioned_6_ranks_4_threads`

The first two fail identically without the change. Whether the other two do was not checked. Confirm all four
pass locally. If they fail locally too, compare against `1021201`.

## After the second round of 2026-12-09

**Physics threading** (`spectral_gwd` and `jules_imp` threaded by column chunks). In the cloud, glob-gal10 at 1
and 4 threads, glob-aqua at 1 and 4 threads, and the SCM tests passed. Not run:

- `regression_atm_glob_gal10_mpi6`
- `regression_atm_glob_aqua_mpi6`
- the `kcap_*` tests for `spectral_gwd` and `jules_imp`

**psy::invoke W2H/W2V** (`w2_parts`; `calc_max_cfl`, `vert_dep_dist_ffsl`, `w3_to_w2_average`,
`consistent_dispersion`). `split_w2_field` now also runs at lowest order, as in `wind_precomputations`. In the
cloud the invoke unit tests and single-rank runge_kutta, semi_implicit, ffsl and baroclinic runs passed. Not run:

- `regression_gm_runge_kutta_1_step_mpi_6_ranks`
- `regression_gm_runge_kutta_30_steps_mpi_2_ranks`
- `regression_gm_ffsl_split_transport_mpi_6_ranks_2_threads`
- `regression_gm_ffsl_met_office_transport_settings_mpi_6_ranks_2_threads`
- every smagorinsky case: `regression_gm_planar_robert_moist_smagorinsky_mpi_5`, `_mpi_5_threads_2`,
  `_100_steps_mpi_5`, `_300_levels_mpi_10`. These are the other users of `w3_to_w2_average`.

**jules_exp and jules_extra threaded by column chunks.** In the cloud, glob-gal10 and glob-aqua at 1 and 4
threads were identical, and the SCM tests passed apart from the 7 known cloud failures. Not run: the `*_mpi6` glob
tests. These matter because `buddy_sea` reads the whole-domain land fraction and winds, including halo cells.

**psy::invoke multidata.** Multidata fields are now real fields. Seven transport loops run through invoke:

- poly1d, poly2d and polyh_wtheta_koren reconstruction
- poly1d vertical W3 reconstruction
- horizontal and vertical mass flux
- poly1d_vert_adv

The multidata halo exchange across ranks is untested. Run:

- `mpi_tests_2_ranks` and `mpi_tests_6_ranks`, which hold the multidata halo exchange unit test
- `regression_gm_runge_kutta_1_step_mpi_6_ranks`
- `regression_gm_runge_kutta_30_steps_mpi_2_ranks`
- `regression_gm_ffsl_split_transport_mpi_6_ranks_2_threads`
- `regression_atm_glob_gal10_mpi6`

`polyh_wtheta_koren` is not exercised by any regression test, so find or make a case that uses the Koren limiter
on Wtheta. `poly1d_reconstruction` is covered only by its unit test.

## Known cloud-only failures

These pass locally:

- 7 atm SCM tests: gal10_comp_tran_ref, gal10_gabls4, gal10_toga, coma9_toga, comorph_dev_toga, gal10_snow,
  ral4_constrain.
- 5 gm_moist_metoffice tests.

## Optional timing check

Get a clean 4-thread before/after of `glob-gal10` with `LFRIC_PHYS_TIMING=1`. In the cloud the 4-thread timings
were taken at load 20–25.

- Before: commit `1021201`.
- After: the `agent-physics` merge.

See the JOURNAL entry of 2026-12-09.
