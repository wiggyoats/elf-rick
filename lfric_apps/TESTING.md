# Testing: how the port is checked, and the results in detail

The README gives the summary. This file has the detail: how to run the tests, what each
dynamics configuration matched, the GPU runs, and how the Fortran reference is built.
For `lfric_atm`, configuration by configuration, see `ATM_SUITE_ROADMAP.md`.

## Running the tests

```bash
cmake --preset release && cmake --build --preset release && ctest --preset release
```

(in `lfric_apps`, with the other repositories beside it: README, Build and run.)

The full suite had 773 tests on 2026-12-28, all passing on the reference machine (AMD
Ryzen 7 5700X3D, 8 cores; `ctest -j4 --timeout 1500`, about an hour): 442 regressions,
236 kernel captures and 95 others. They are:

- unit tests, and the halo-exchange tests on 1, 2 and 6 processes;
- `kcap_*`: every ported `lfric_atm` physics kernel, checked bit for bit against calls
  captured from the Fortran (`reference/kcap`). The captures are not committed, so these
  tests run only where they were made;
- regressions (`regression_*`, `atm_*`): a whole run of an app, whose log lines and
  checksums must be identical to the Fortran's run of the same configuration on the same
  number of processes. A few also compare the diagnostics file (`compare_nc.sh`).

Other presets: `debug` (unoptimised, bounds-checked; too slow for the `gravity_wave`
regressions), `checked` (optimised, bounds-checked) and `release-rsolver64` (a 64-bit
solver, as LFRic's `rsolver64` builds; its `ctest` runs the tests whose Fortran
reference was made with a 64-bit solver (204 on 2026-12-21), marked by a file `rsolver64` in the reference
directory).

Not in the suite: the full 864-step `dcmip200` run (about 4 minutes;
`reference/gm-dcmip200-c24-864-mpi6` holds its Fortran output).

`compare.py` compares a port run with a Fortran run by hand. Two environment variables
help when hunting a difference: `LFRIC_TRACE=1` logs a fingerprint of chosen fields,
and `LFRIC_DUMP_GCR=first,last` writes the outer solver's vectors for those iterations
as raw files.

### What a fresh clone runs

Measured on 2026-12-28 on the reference machine, from a new clone:

| set-up | tests registered | pass | skipped |
|---|---|---|---|
| the clone alone | 537 | 220 | 317 |
| with XIOS, SOCRATES, `lfric_core` and `lfric_apps` in `reference/src` | 537 | 352 | 185 |
| the reference machine | 773 | 773 | 0 |

`reference/scripts/setup_cloud.sh` makes the second set-up on Ubuntu 24.04 (it installs packages, so read it
first); it gets everything from public repositories. A test is skipped, with the reason in its output
(`ctest -V`), when its run stops and an input is missing. The 185 want:

- the Met Office's C12 start dump, RADAER's tables or FastJX's data, which are not in the repository;
- stand-in ancillaries, boundary, nudging or increment files: `reference/scripts/make_glob_cases.sh` makes them;
- checkpoints written by the Fortran, for the restart cases (large, so not in git).

The other 236 tests, `kcap_*`, need the calls captured from the Fortran and are not registered without them. Some
comparisons of output files are left out too where the Fortran's file is not in git; the test's output says so.

### On other machines

The references were made on the reference machine. On another CPU or libm a few tests
differ in the last bits even though both codes are right, because the Fortran's own
results change: 3 single-column tests through glibc's `erf` (not correctly rounded in
older glibc), and 5 `gm_moist_metoffice` tests and 4 single-column tests through
gfortran's CPU-specific `MATMUL`. On another machine, build the Fortran there and
compare against that (`BENCHMARKING.md` describes how).

## Results in detail: the dynamics apps

Each reproduces the unmodified Fortran, built here, **bit for bit**: every number
in the logs and every checksum, on the same number of MPI processes.

### simple_diffusion

On the Met Office regression configuration for this app (C24 cubed sphere, 10 layers,
10 steps):

| MPI processes | Min/max log lines identical | Checksum (both codes) |
|---|---|---|
| 1 | 20 of 20 | `41EA61FC1683B987` |
| 2 | 20 of 20 | `41EA5D878E999C11` |
| 3 | 20 of 20 | `41EA6228828BC889` |
| 6 | 20 of 20 | `41EA6837601E2DF7` |
| 12 | 20 of 20 | `41EA60D8C82C3508` |
| 24 | 20 of 20 | `41EA5D927B8719D0` |

Also identical: 300-step runs on 1 and 6 processes (600 of 600 lines), Kokkos threads
on a single process (1, 8, 16 threads), and MPI with threads (6 × 2, 2 × 8).

The same holds in LFRic's native cubed-sphere coordinates, on a freshly generated mesh:

| Configuration | Checksum (both codes) |
|---|---|
| Coordinates in Wtheta or Wchi, 10 steps | `41EA61FD968B25BD` |
| Wtheta, 300 steps, 8 threads | `41EA5A1EDAA8C3E3` |
| Wtheta, 6 MPI processes | `41EA6839CF358249` |

The app's shipped example is also reproduced exactly (600 of 600 lines and a NaN
checksum), in the Fortran's loop order. That run is numerically broken in the Fortran
itself; see "Findings about LFRic" below.

The checksum is the 64-bit pattern of the field's sum of squares, so equal checksums
mean the two codes agree to the last bit. Checksums differ between process counts
because each process fills its own cells from the same random stream; the Fortran
does the same.

### gravity_wave

Compared in the Fortran's loop order on one thread per process (`--reference-order`).
"Lines" are the numeric log lines: every solver residual and field range.

| Configuration | Processes | Steps | Lines identical |
|---|---|---|---|
| Diagonal pressure preconditioner, C24 | 1, 2, 3, 6, 12, 24 | 4 | all (3085–3138 each) |
| Same | 1, 6 | 36 | 412 of 412 |
| Met Office `default-C24` test (tridiagonal preconditioner) | 1, 6 | 36 | 412 of 412 |
| Same, 4 steps with full solver logging | 1, 2, 6 | 4 | all (1533–1547 each) |
| Same in native coordinates | 1 | 4 | 1572 of 1572 |
| Shipped example: 4-level multigrid, C16 to C2 | 1, 2, 6 | 36 | 408 of 408 |
| Met Office `multigrid-C24_MG` test: 4 levels, C24 to C3 | 1, 6 | 36 | 142 of 142 |

The three checksums (wind, buoyancy, pressure) are identical in every row. For the
Met Office `default-C24` test on one process they are `4332D71A7702851C`,
`3F969B98A5FDF167`, `41182ED0EEA7F003`.

Without `--reference-order` the port runs its shared-write loops by colour on Kokkos
threads. For `gravity_wave` that changes the result by about 1e-7 relative (the same
on 1 and 8 threads), as it does between LFRic's own serial and OpenMP builds; that
mode was not compared with a threaded Fortran run.

### gungho_model

Fortran loop order. Single process unless stated.

| Configuration | Steps | Lines identical |
|---|---|---|
| Met Office `no-timestep-method-C12` (the initial state) | – | all |
| Met Office `runge-kutta-for-linear-C12` | 30 | 1082 of 1082 |
| Same, one step; same, not rotating | 1 | all |
| Same with five-stage transport | 5 | 182 of 182 |
| Met Office `semi-implicit-for-linear-C12` | 3 | 128 of 128 |
| Same at debug log level (per-equation residuals) | 1 | all |
| Same with tolerances tightened so the solvers iterate | 2 | 217 of 217 |
| Runge-Kutta on 2 and 6 processes | 30 | 1082 of 1082 |
| Semi-implicit on 2, 3, 6, 12 and 24 processes | 3 | 128 of 128 |
| Semi-implicit on 8 threads; on 6 processes x 2 threads | 3 | all |
| With the DCMIP 2.0.0 mountain (2 km): initial state, Runge-Kutta, semi-implicit | –, 30, 3 | all |
| Mountain with smooth level stretching; with `lagged_orog` off | 3 | 131 of 131 |
| Mountain, Runge-Kutta on 6 processes; semi-implicit on 6 x 2 threads | 30, 3 | all |
| Mountain with the DCMIP 2.0.0 constant-lapse-rate state, a projected constant wind and full (not vertical-only) buoyancy terms: initial state, Runge-Kutta, semi-implicit | –, 30, 3 | all |
| Same, semi-implicit with tightened tolerances; on 6 x 2 threads | 2, 3 | all (258; 134) |
| Semi-implicit with the 4-level multigrid pressure preconditioner (C24 to C3): under BiCGStab, alone (as the Met Office's `dcmip200`), tightened tolerances | 3, 3, 2 | all (128; 104; 231) |
| Multigrid with the mountain, lapse-rate state and full buoyancy terms; on 6 x 2 threads | 3 | 104 of 104 |
| Split FFSL transport of all three fields (V-H-V, SWIFT, special panel edges; theta in consistent form on the shifted mesh); 1, 1 x 8, 6, 6 x 2 | 3 | 122 of 122 |
| Same with the Met Office's full `dcmip200` transport options (relaxed limiter for theta, Watkins wind adjustment, departure-point Courant numbers); 1, 6 x 2 | 3 | all |
| **Met Office `dcmip200`** (C24, 30 levels, multigrid, FFSL): 1 process; at debug log level; 6 x 2 threads | 5, 1, 5 | all |
| **Met Office `dcmip200`, the full run** (6 days), 6 processes | 864 | 27657 of 27657 |
| Diagnostic output through XIOS (`lfric_diag.nc`, UGRID): semi-implicit C12, every step; 1, 1 x 8, 6, 6 x 2 | 3 | all; the file identical value for value |
| **Moist dynamics**: the deep baroclinic wave with `traditional` moisture in a deep, rotating atmosphere (dcmip200 grid and transport, no physics): initial state; 1, 1 x 8, 6 x 2 | –, 3 | all, including the six mixing-ratio checksums |
| The Met Office `moist_baroclinic_orog` options without physics (dcmip levels, bell mountain, projected equation of state, moist theta source, solver moisture conservation), C24; 1, 1 x 8, 6 x 2 | 3 | all |
| The Met Office `moist_baroclinic_orog` test with its physics (`use_physics`, `cloud='evap_condense'` at the fast placement, `zero_w2v_wind`, sampled physics fields), C24; 1, 1 x 8, 6 x 2 | 3 | all, including the `dtheta` and physics-wind log lines |
| The same test on its own mesh, C48 (multigrid C48 to C6, generated here with LFRic's mesh generator); 1 x 8, 6; and the full 10-day run on 12 processes | 3; 480; 960 | all (40196 log lines over 10 days) |
| The Met Office dry `baroclinic` tests (deep baroclinic wave with the perturbed wind; C24 and C48, the `alt3` options, and `baroclinic-pert` with its random initial perturbation drawn with gfortran's generator); 1, 6 | 3 | all |
| The Met Office `sbr` tests (solid-body rotation, deep atmosphere, the UM 70-level set to 80 km); C24 on 6 processes and the `alt3` options on 1 | 3 | all |
| Met Office `dcmip301` (semi-implicit and Runge-Kutta) and `held-suarez` (Held-Suarez forcing in slow physics); 1 and 6 | 3 | all |
| Met Office `earth-like` and `tidally-locked-earth` (isothermal start, planet forcings, the damping layer); 6 | 3 | all |
| Met Office TR-BDF2 tests (`baroclinic`, `held-suarez`, `sbr` with `method='tr_bdf2'`); 1 and 6 | 3 | all |
| Met Office `shallow-hot-jupiter` (conservation diagnostics: energy, angular momentum and entropy budgets, compared to 24 digits); 6 | 3 | all |
| **Planar**: Met Office `skamarock_klemp_gw_p0` (biperiodic 300 x 8 channel, FFSL, multigrid); 1 and 5 | 3 | all |
| **Planar**: Met Office `schar_cart` and `agnesi_hyd_cart` (analytic mountains, damping layer, sampled initial wind) and the TR-BDF2 variants of Schär and Skamarock-Klemp; 1 | 3 | all |
| **Planar**: Met Office `straka_200m` (density current, constant viscosity), its `alt3` options and TR-BDF2 variant; 1 | 3 | all |
| **Planar**: Met Office `schar_cart-consistent` (consistent-metric transport); 1 | 3 | all |
| **Planar**: Met Office `schar_cart-alt2` (the vector-invariant momentum equation in the semi-implicit solver, vorticity in W1 edge elements, theta eliminated analytically, projected equation of state, method-of-lines transport with 1D reconstruction and clipping, consistent metric); 1, 5, 5 x 3; and with discrete elimination | 10 | all |
| **Higher-order elements**: Met Office `skamarock_klemp_gw_p1` (element order 1: the momentum formulation, analytic elimination, the pressure operator applied without an assembled stencil, BiCGStab with the diagonal preconditioner, FEM transport) and the mixed orders `_ph1pv0` and `_ph0pv1`; 1, 3 x 2 (p1), 6 x 2 (mixed) | 5 | all (but the Lipschitz lines, Finding 18) |
| **Planar moist bubbles**: Met Office `bryan_fritsch-dry` and `-moist` (Bryan and Fritsch's bubble, saturated start found by nested Picard iterations on theta_e; the moist one with `evap_condense` physics) and `grabowski-clark` (unsaturated start for a relative-humidity bubble, multigrid); 1 x 4 and 10 (the rose-stem process count, row decomposition) | 10 | all |
| **Planar**: Met Office `warm3dbubble` (Kelly and Giraldo's 3D bubble, 100 x 100 x 150); 5 and 5 x 3 | 10 | all |
| **Planar**: Met Office `robert-moist-smag` (Robert's moist bubble: saturated start, horizontal Smagorinsky mixing with conservative, density-weighted fluxes on the shifted mesh); 5 and 5 x 2 over 10 steps, 5 x 2 over 100; `robert-moist-smag-l300` (300 levels) on 10; and with Smagorinsky off | 10, 100 | all |
| **Planar**: the Met Office single-column tests (4 x 4 cells): `rh_init` (absolute-temperature and relative-humidity profile start), `force_profile` (prescribed tendencies), `geostrophic` (1440 steps), `relax_profile` (relaxation); dynamics off in the last three, Galerkin-projected physics fields; 1 process, and 2 processes or 2 threads for the last three | 90, 1440 | all |
| **Planar**: Met Office `straka_200m-alt2` (3D method of lines with 1D reconstruction and clipping, consistent metric, the momentum formulation; pre-partitioned mesh); 8 and 8 x 2 over 10 steps, 8 over the full 180 | 10, 180 | all |
| **Planar**: Met Office `straka_200m-alt1` (split transport: method-of-lines horizontal steps with the Koren limiter, non-unity vertical FFSL for density, vertical cubic-Hermite semi-Lagrangian steps with the relaxed limiter in log space, the cheap update, the density predictor; 64-bit solver, as the Met Office runs it); 1, 8 and 8 x 2 over 10 steps, 8 over the full 180 | 10, 180 | all |
| **Planar**: Met Office `robert-moist-lam` (Robert's moist bubble as a limited-area model: coordinate-based masks and blending, analytic LBCs, masked solver and multigrid, on the periodic mesh); 5 and 5 x 2 over 10 steps, 5 over the full 648 | 10, 648 | all |
| Met Office `baroclinic-alt2-C24_MG_op` and `sbr-alt2-C24_MG_op` (the alt2 options on the sphere: conjugate-gradient mass solves, transport on the extended mesh across panel edges; the mesh read from the generator's pre-partitioned files); 6, 6 x 4; and the same options on `C24_MG` | 3 | all |

Runge-Kutta, 30 steps: rho `40A3EC6B5F76F0CA`, theta `41BEDEE1B8CBB56F`,
u `43A9CD8E7B0FA0C0`. The first two are also exactly the Met Office's published
values for this test; their wind checksum agrees to nine digits.

Semi-implicit, 3 steps: rho `40A3EC6A14AC65B7`, theta `41BEDEE1880FB537`,
u `4316C180C0B73001`. The Met Office's stored values differ from these in the last
digit for rho and theta and agree to nine digits for wind (their two platforms
differ from each other by as much). The Met Office test's linear solvers stop
after one iteration; the tightened run makes block GCR restart up to six times.

`dcmip200`, 864 steps on 6 processes: rho `40E8EBCD2FEB4055`, theta
`4204E5A9894FB9A8`, u `43F4FE3DAD53DE26`. The Met Office's known-good values are rho
`40E8EBCD2FEB4065`, theta `4204E5A9894FB99D`, u `43F4FE3DAD48953A`: about 15 digits
for rho and theta and 11 for wind, as close as their two platforms are to each other.

`JOURNAL.md` records how this was reached, including what went wrong.

## On the GPU (CUDA)

Since 2026-12-16 the port also builds with Kokkos's CUDA backend (CUDA 13.1, Ampere,
`--fmad=false`) and runs on one NVIDIA RTX 3070 (8 GB), with the same results as the
CPU and the Fortran, bit for bit:

- every unit test, and every one-rank regression and captured-kernel test that fits in
  about 4 GB, including the `lfric_atm` single-column and C12 global cases;
- every 6-rank `lfric_atm` case (20 of them), and the limited-area, biperiodic and
  planar multi-rank cases that fit on the card.

The CUDA build (Kokkos's `nvcc_wrapper` as the compiler). `lfric_core` adds
`--fmad=false` (without it the results differ from the CPU's in the last bits) and
`--expt-relaxed-constexpr` itself whenever Kokkos is built for CUDA:

```bash
cmake -S . -B build/cuda -DCMAKE_BUILD_TYPE=Release -DKokkos_ENABLE_CUDA=ON -DKokkos_ARCH_AMPERE86=ON \
  -DCMAKE_CXX_COMPILER=$PWD/build/release/_deps/kokkos-src/bin/nvcc_wrapper \
  -DLFRIC_REFERENCE_DIR=$PWD/reference/run-kgo -DLFRIC_XIOS_DIR=$PWD/reference/src/xios-par
```

(`LFRIC_XIOS_DIR` is set by the presets; without it the `lfric_atm` cases stop at start-up.)

How results stay identical on the GPU:

- **Maths library.** CUDA's `exp`, `log`, `pow`, `sin`, `cos` and the like differ from
  glibc's in the last bits for between 0.03 % and 46 % of arguments (measured on a
  million random arguments each); `sqrt` and division agree exactly. So device code never
  calls CUDA's: kernels call libm through `psy::` / `lfric::dlibm` (`lfric_core`'s
  `support/device_libm.hpp`), which on the device runs ports of glibc 2.43's own routines, bit
  for bit (`support/glibc_libm*.hpp`; checked by the programs in `tests/libm`). Ported: `exp`, `log`, `log10`,
  `pow`, `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2` and `tanh` in double precision, and `exp`, `log`,
  `pow` and `tan` in single. They follow the FMA variants glibc picks on the reference machine. A
  kernel that needs any other libm function declares `host_libm` and its loop runs on the host; no
  kernel does at present. (The last three, in `nudging_kernels.hpp` and `skeb_kernels.hpp`, were moved to the device on
  2026-12-22; the `*_nudge_*` and `*_stph*` tests pass on the GPU.)
- **Physics.** Most of the translated physics runs on the host in a CUDA build, whatever it calls; the
  kernels moved to the device so far are listed in `ATM_SUITE_ROADMAP.md`, "GPU (CUDA) backend".
- **Memory.** Fields live in CUDA managed memory, so the translated physics, I/O and
  halo exchange read them on the host. Before each loop the port prefetches its fields
  to where the loop runs.
- **Order.** Sums in the Fortran's order (`--reference-order`) and loops where two cells
  write the same value run in cell order on the host, as on the CPU.

### The 16 tests that fail on the GPU, and why

These fail in the default CUDA build on this card. They are limits of that build and of 8 GB, not
regressions, and all 16 pass on the CPU. The last full GPU gate (4b08ab98, 2026-12-28) ran all 792 tests of the CUDA
build (the CPU's, less `dev_column_lanes`, and 20 of the radiation's device code): 776 passed and these 16 failed. A failure
outside this list needs looking into, unless it is a newer test that hits one of the two limits below.

Two limits are behind them. Kernels with per-thread column arrays are compiled for a fixed number of layers, 128 on CUDA
(`LFRIC_MAX_COLUMN_LAYERS`, `lfric_core`'s `infrastructure/constants.hpp`), and a longer column stops the run with
"too many layers". And each process makes the CUDA runtime reserve local memory for those arrays for every
resident thread, so the memory needed grows with the layer limit and with the number of ranks sharing the card; when it
does not fit, the run stops with "CUDA kernel launch failed: out of memory".

| tests (`regression_...`) | ranks | layers | why it fails | in another build (2026-12-18 and 2026-12-20) |
|---|---|---|---|---|
| `gm_planar_agnesi_mountain` | 1 | 200 | more than 128 layers | passes with 320 layers |
| `gm_planar_warm3dbubble_mpi_5`, `..._mpi_5_threads_3` | 5 | 150 | more than 128 layers | pass with 160 layers, under MPS |
| `gm_planar_robert_moist_no_smagorinsky_mpi_5`, `gm_planar_robert_moist_smagorinsky_mpi_5`, `..._mpi_5_threads_2`, `..._100_steps_mpi_5` | 5 | 150 | more than 128 layers | pass with 160 layers, under MPS |
| `gm_planar_robert_moist_lam_mpi_5`, `..._mpi_5_threads_2` | 5 | 150 | more than 128 layers | pass with 160 layers, under MPS |
| `gm_planar_robert_moist_smagorinsky_300_levels_mpi_10` | 10 | 300 | more than 128 layers | out of memory with 320 layers: cannot run on this card |
| `gm_planar_bryan_fritsch_dry_mpi_10_ranks`, `gm_planar_bryan_fritsch_moist_mpi_10_ranks`, `gm_planar_grabowski_clark_mpi_10_ranks` | 10 | 100 | out of memory: ten processes on 8 GB | no passing GPU run is recorded |
| `atm_lam_ral4_2T_seuk`, `atm_lam_ral4_lbcfile_2T_seuk` | 8 | 70 | out of memory: eight processes on 8 GB | pass with 80 layers |
| `atm_lam_ral4_dump_2T_seuk` (new, 2026-12-27) | 8 | 70 | out of memory: eight processes on 8 GB | passes with column scratch (below) |

The other builds are the configure line above with `-DLFRIC_MAX_COLUMN_LAYERS=160` (or 320, 80) in a build directory of their own.
Do not raise the default to cover them all: with 320 layers the 5-rank cases run out of memory too.

`-DLFRIC_DYNAMIC_COLUMN_SCRATCH=ON` (off by default) removes both limits in one build: the
column arrays then follow the column's length at run time and live in a pool of device memory
(`lfric_core`'s `infrastructure/column_scratch.hpp`, `column_pool.hpp`; `LFRIC_COLUMN_SCRATCH_MB` in the environment caps the pool, default 64 per
process). With it all 714 GPU tests of 2026-12-23 pass (71b0cb61), and all 16 above on 2026-12-28 (4b08ab98; the other tests were not run
with it on that commit). It costs about 1% on one process: `glob_aqua` 25.7 s against 25.4 s, `glob_gal10` 38.0 s against 37.7 s (medians of four runs each, alternating). The same option on a CPU build uses a buffer per host thread, which, with `-DLFRIC_COLUMN_SCRATCH_CHECK=ON` to check every index, tests
the kernels' side of it without a GPU: 695 of 695 pass on the reference machine. (A first run got 693: `regression_atm_glob_aqua_threads_8` and
`regression_atm_glob_gal10_threads_8` ran out of time, 1500 s, on an overloaded machine; both have passed since.)

### The optional GPU switches on a nearly full card

The nine `LFRIC_*_DEVICE=1` switches (radiation, microphysics, orographic drag, spectral drag, surface, surface implicit, surface extra, second
boundary-layer part, convection) are off by default. Each passes its tests alone, and with all nine set 156 of the 158 `regression_atm_` tests of the direct
(not MPS) groups pass; the other two are the known `lam_ral4` ones above.

**All nine with six processes do not work on an 8 GB card.** Of the 33 six-process tests that finished (145334ee, 2026-12-24) 8 passed, 12 ran into the 1500 s limit,
6 stopped with an illegal address and 7 could not open the device, each straight after a timeout. None finished with a wrong answer. With default settings
the same tests pass. The likely reason is memory (about 1.1 GB per process was seen in use), which is not shown.

With the card nearly full a run can also be very slow, while managed memory moves to and fro: `glob_gal10` on one process with 5100 or 5300 MB held took from 68 s
to more than 1000 s. Leave memory free, or set fewer switches.

`LFRIC_RESIDENT=1` (off by default) keeps the physics fields on the device between those kernels instead of sending every argument both ways for each
call (`lfric_core/support/resident.hpp`; `LFRIC_RESIDENT=check` tests its bookkeeping in any build, `LFRIC_RESIDENT_BYTES=1` counts what is moved). One
process, whole test in seconds, medians of four runs each, alternating (4b08ab98, 2026-12-28); every run gave the reference's bits:

| test | no switch | all nine | all nine and `LFRIC_RESIDENT=1` |
|---|---|---|---|
| `glob_aqua` | 25.8 | 27.0 | 21.5 |
| `glob_gal10` | 37.7 | 40.1 | 35.3 |

It has been run with the nine switches on these two and `glob_gal10_dump_ancil_murk` only, on one process.

Timings on this one card are given for orientation only; they are not a performance
result (the cases are C12, small enough that launch and synchronisation costs
dominate, and the CPU comparisons were made on a shared, loaded machine). One process:
C12 aquaplanet 29 s, `glob-gal10` 47 s. Six processes need NVIDIA MPS
(`tests/gpu_mps_run.sh`) to share the card efficiently: with it the aquaplanet
takes 31 s instead of 82 s, and the 20 six-rank cases 409 s instead of 967 s.

There is no CUDA preset in `CMakePresets.json` yet (the compiler path is only known after a
first configure); the configure line is above.

## The Fortran reference build

Built from source here: XIOS2 (from the IPSL GitLab mirror), YAXT 0.11.5.2, PSyclone 3.3.1
and rose_picker in `reference/venv`, with the system gfortran 15.2, OpenMPI 5 and serial
NetCDF. Two changes were made to the run configuration, none to the source:

- `using_server` set to false in `iodef.xml`, as no XIOS server process is started.
- `write_diag` is false, as in the Met Office test. XIOS built against serial NetCDF
  cannot write UGRID files, so diagnostic output fails if it is switched on.

Since 2026-11-27 a second XIOS (`reference/src/xios-par`) is built against the system's
MPI NetCDF and OpenMPI HDF5, and `reference/scripts/build_gungho_model_xios_par.sh`
links the model against it. That build writes UGRID diagnostics into one file from any
number of processes (`reference/gm-io-si`, `-mpi6`).

`lfric_atm` (2026-12-03): `reference/scripts/build_lfric_atm.sh`, after shumlib is
built into `reference/install/shumlib`; the external science repositories are cloned
over https at the commits in `lfric_apps/dependencies.yaml`. Run directories live in
`reference/atm` (`make_atm_case.sh`, `run_atm.sh`); a gcov build
(`build_lfric_atm_coverage.sh`, `atm_coverage.py`) shows what a case executes.
See `ATM_PLAN.md`.

On a fresh Ubuntu 24.04 machine (such as a cloud session) `reference/scripts/setup_cloud.sh` installs and builds
what the port's tests need. `build_lfric_atm_cloud.sh` and `build_gungho_model_cloud.sh` build the Fortran
there. Built so on an Intel Xeon, the Fortran gives the committed glob-gal10, glob-aqua and glob-aqua-mpi6 results
bit for bit; the 12 tests that depend on the machine are listed under "On other machines" above.
