# At how many columns does the device beat the host?

`run_bench.py` runs `glob-aqua` (38 layers) and `glob-gal10` (70 layers) on cubed-sphere meshes of several sizes: with the CPU build, with
the CUDA build and its physics on the host, and with each device switch. A device run counts only when its checksums and every value of
its end-of-run checkpoint are the host's bit for bit. The result is a table per kernel: seconds per call, columns, and where the device
overtakes the host. **Nothing here has been run yet**; only the bookkeeping was tried, on made-up results.

## Steps (in `lfric_apps`)

1. Build both: `cmake --preset release && cmake --build --preset release -j8`, and the CUDA build of `TESTING.md` into `build/cuda`.
   The build should hold every device branch to be measured; a switch whose name is not in the binary is skipped and listed.
2. For the CUDA runs: `export LD_LIBRARY_PATH=<CUDA>/lib64:$LD_LIBRARY_PATH` as for the GPU tests.
3. `tests/bench/run_bench.py prepare` makes the meshes and cases in `build/bench` (seconds; the mesh generator runs on one core).
4. `tests/bench/run_bench.py plan` lists the runs and their memory.
5. `tests/bench/run_bench.py run` does them. Each GPU run is at most 28 minutes and is started through `gpu_run.py`, the GPU job
   queue of the reference machine, which is not in this repository: name another launcher that takes the same arguments with `--gpu-run`. It can be stopped at any time; finished runs are kept until the binary or the thread count changes.
   Start small: `--cases aqua --meshes 12,24 --switches bl2`.
6. `tests/bench/run_bench.py table` writes `build/bench/table.md` and `table.csv`, also while runs are missing.

Host times need a quiet machine: nothing else on the cores, and the same `--threads` throughout (default 8).

## Meshes and memory

Both cases start from analytic profiles and read no ancillaries or dump, so another resolution needs only a mesh. LFRic's generator
(`reference/src/lfric_core/mesh_tools/bin/cubedsphere_mesh_generator`) makes any size; the reference data has C12 and C24, and C48 only as a multigrid
mesh. The estimate scales the C12 run's peak on the CPU (441 and 707 MB, `tests/test_memory.txt`) with the number of cells:

| mesh | columns | aqua, GB | gal10, GB |
|---|---|---|---|
| C12 | 864 | 0.4 | 0.7 |
| C24 | 3456 | 1.5 | 2.5 |
| C32 | 6144 | 2.5 | 4.4 |
| C40 | 9600 | 3.9 | 6.8 |
| C48 | 13824 | 5.6 | 9.8 |
| C96 | 55296 | 21.9 | 39.0 |

C96 does not fit the 8 GB card in one process, by a wide margin. `glob-gal10` on C48 probably does not either: the defaults stop at C40 for it, and
`--meshes 48 --allow-paging` runs it all the same. The fields are managed memory, so the driver pages instead of failing, but then
the times show the paging. `gpu_mem.txt` in each run directory samples what the card really used; correct the estimate from it.
The time step is 1800 s up to C48, as in the suite, and 900 s on C96.

## The switches

| name | variable | kernels |
|---|---|---|
| phys | `LFRIC_PHYS_DEVICE` (on by default) | bl_exp, bl_imp, pc2_checks, pc2_conv_coupling |
| conv | `LFRIC_CONV_DEVICE` | conv_gr |
| mphys | `LFRIC_MPHYS_DEVICE` | mphys |
| rad | `LFRIC_RAD_DEVICE` | lw, sw, lw_inc, sw_inc |
| bl2 | `LFRIC_BL2_DEVICE` | bl_exp, bl_exp_du, bl_imp, bl_imp_du, bl_imp2, sw_rad_tile |
| surface | `LFRIC_SURFACE_DEVICE` | jules_exp |
| surface_imp | `LFRIC_SURFACE_IMP_DEVICE` | jules_imp |
| surface_extra | `LFRIC_SURFACE_EXTRA_DEVICE` | jules_extra |
| orographic | `LFRIC_OROGRAPHIC_DEVICE` | orographic_drag |
| spectral | `LFRIC_SPECTRAL_DEVICE` | spectral_gwd |
| all | all of them | |

A build of the branch `device-conv` alone has no `LFRIC_CONV_DEVICE`: there conv_gr follows `LFRIC_PHYS_DEVICE`, and the kit does not list it.
`glob-aqua` has no land and neither gravity-wave scheme, so those kernels appear only for `glob-gal10`.

**What these cases do not check.** Every column of a case has the same surface: no land in `glob-aqua`, half land and half sea in
`glob-gal10`. So land and sea columns never run side by side in one warp, and `buddy_sea` never finds a sea neighbour. Equal fields
here say little about `jules_exp`, `jules_imp` and `jules_extra` on a real coastline: run `regression_atm_glob_gal10_dump_ancil_murk` with the switches on for that.

## Reading the table

- **Times** are of the whole call site (`LFRIC_PHYS_TIMING`): building the arguments, the kernel and the copies. A short and a long run are
  subtracted, so first-call costs are not in them.
- **crossover** is interpolated between two meshes. Past the largest mesh it is a straight line drawn on, so treat it as a guess.
- **Fallbacks.** A probe run per switch, not timed, turns on the peak and `LFRIC_*_TIMING` printouts. If they say a kernel used the host code,
  the table says so instead of giving a crossover. pc2_checks and pc2_conv_coupling print nothing, so for them this is not known
  (`?` in `table.csv`). Radiation prints one line for the longwave and the shortwave together.
- **WRONG RESULT** in the notes: that run's times are left out. To find the kernel, run the two `run.sh` scripts again with
  `LFRIC_KCAP_DIR` set to two empty directories and give both to `reference/kcap/compare_captures.py`.
