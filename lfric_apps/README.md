# Elfric: the Met Office LFRic model in C++ and Kokkos

A port of the Met Office's LFRic atmosphere model from Fortran and PSyclone to C++20 and
Kokkos, checked **bit for bit** against the unmodified Fortran: every number in the logs
and every checksum, run by run, on the same number of processes.

It began on 2026-11-24 as a pilot to find out whether a port can be checked exactly
against the Fortran. It now covers LFRic's dynamical core and most of the full
atmosphere model, `lfric_atm`, including the UM physics, JULES, SOCRATES, CASIM and
UKCA, and it runs on CPUs (MPI and OpenMP) and on an NVIDIA GPU (CUDA).

This is an independent, personal port, not affiliated with or endorsed by the Met
Office. It is derived from LFRic, Crown Copyright Met Office, and like LFRic it is
under the BSD 3-Clause Licence, except the maths routines ported from the GNU C Library
(LGPL 2.1 or later); see `LICENCE`. It was made from `lfric_core` commit
`09be4966f7b383b80fd57ab705e015805216c19a` and `lfric_apps` commit
`614dccfdccbef465f009b59bc2f7a64ee88bf2ce`.

## Status (December 2026)

Everything below matches the Fortran built on the reference machine, bit for bit.

- **`simple_diffusion` and `gravity_wave`**, LFRic's mini-app and the linear core of its
  dynamics (mixed finite elements, nested Krylov solvers in mixed precision, multigrid),
  on 1 to 24 processes.
- **`gungho_model`, the dynamical core**, on most of the Met Office's test
  configurations: semi-implicit, Runge-Kutta and TR-BDF2 time stepping; method-of-lines
  and FFSL transport; dry and moist; the deep baroclinic wave, DCMIP tests, Held-Suarez,
  hot Jupiters, planar mountain and bubble tests, limited-area runs, higher-order
  elements. Among them the full Met Office `dcmip200` run (6 days, 864 steps) and
  `moist_baroclinic_orog` on C48 (10 days, 960 steps).
- **`lfric_atm`, the full model**, taking the Met Office's rose-stem suite (102 tasks,
  about 45 distinct configurations) as the list to cover:
  - every single-column task in the suite;
  - the global configurations (gal10, gc6, CoMorph, CASIM, UKCA chemistry and GLOMAP
    aerosol, StratTrop, RADAER, stochastic physics, COSP, nudging, the incremental
    analysis update, checkpoint and restart), on 1 and 6 processes;
  - the limited-area RAL configurations on the rotated SE-UK mesh, up to 8 processes;
  - the exoplanet tasks that the available radiation data allows.

  The Met Office's input data is not in this repository. Of it, only the suite's C12 start
  dump and the aerosol radiation tables were available here: about 110 of the reference
  cases start from that dump. The other global and limited-area cases start from an
  analytic state, at C12 to C48. Ancillaries, boundary files (LBC), nudging files, analysis
  increments (IAU) and the regional start dump are stand-ins, made in the same formats by
  `reference/scripts`. `ATM_SUITE_ROADMAP.md` gives the state of every configuration.
- **On the GPU** (one RTX 3070, CUDA), 776 of the 792 tests in the last full run (2026-12-28) give the
  same bits as the CPU. The other 16 need more layers than the CUDA build allows by default or more
  memory than the card has (listed in `TESTING.md`). CUDA's `exp`, `sin` and the like differ from glibc's in the last bits, so loops that
  call them use ports of glibc's own routines on the device.
  Most of the physics also still runs on the CPU in this build.

An option the port has not ported stops the run with a message rather than running
something different.

The test suite has 773 tests, all passing on the reference machine (`TESTING.md`).

## What is not established

- **No performance result.** The test cases are small (C12 to C48), chosen to compare
  quickly, and the Fortran reference is a debug build. A like-for-like benchmark on an
  HPC system is the next step (`BENCHMARKING.md`). The GPU timings in
  `TESTING.md` are for orientation only.
- **No scaling result.** Everything ran on one 8-core machine (up to 24 processes,
  oversubscribed). The MPI set-up code is simple and would not scale to large meshes.
- **"Bit for bit" is relative to the reference machine** (AMD Ryzen 7 5700X3D, gfortran
  15.2, Open MPI). The Fortran's own last bits change with the CPU (gfortran's `MATMUL`)
  and the maths library (`erf`), and the port copies what they do there. On another
  machine, compare against the Fortran built on that machine.
- **The Met Office's own published checksums are not reproduced**, only approached (to
  nine digits for `gravity_wave`, 11 to 15 for `dcmip200`), as with their two platforms
  against each other. Their compiler is gfortran 12.2.
- **One GPU.** No other NVIDIA card, and no AMD or Intel GPU backend, has been tried.
- **Input files are read through XIOS only** (as `lfric_atm` reads them: checkpoint, start dump, ancillaries, LBC, IAU
  and nudging files). The earlier NetCDF readers were removed on 2026-12-20 once the XIOS ones had been shown value for
  value identical to them on 1 and 6 ranks. That was checked on the suite's C12 start dump and on stand-in files for the
  rest (ancillaries, LBC, IAU, nudging). XIOS holds more memory than the NetCDF
  path did; that was accepted (see `JOURNAL.md`, "Reading through XIOS" and "Integration of the four branches").
  NetCDF remains where the Fortran uses it too: the time dimensions of the files (`sync_time_dimensions`), the UGRID mesh
  files, and the test comparison tools.
- **Not run as the suite runs it**: the 74 global and regional tasks, whose own input data is
  missing here. Two of them also need an ocean model (`SUITE_STATUS.md`).
- **Not ported**: some individual options (`OPTION_AUDIT.md`) and diagnostics
  (`DIAGNOSTIC_AUDIT.md`). 70 diagnostics are ported but have not been compared with the Fortran; the
  port writes them only when asked to with `LFRIC_UNVERIFIED=1`.

## Findings about LFRic

Porting line by line turned up problems in the Fortran itself; the port copies them so
that it stays bit for bit. `UPSTREAM_ISSUES.md` lists them, with evidence, to pass to
the Met Office. Some examples:

- JULES's ocean-albedo wavelength table has `00.0` where `800.0` should be, so the
  sea-surface albedo is interpolated over a non-monotonic table in the near infrared.
- LFRic's BiCGStab ignores its tolerance unless convergence monitoring is switched on.
- The "ssp4" Runge-Kutta scheme does not combine its stages.
- Missing inputs pass through as LFRic's missing-data marker (-1073741824) instead of
  being rejected; the shipped `simple_diffusion` example overflows because of it.

## Why bit for bit is possible

- Both codes call the same maths library and the same MPI reductions.
- The port keeps the Fortran's order of arithmetic, of random-number draws and of
  summation across cells, and its precision: which values are 32-bit, and where each is
  rounded.
- Each multiply and add is rounded separately (`-ffp-contract=off`), except where
  gfortran's runtime `MATMUL` fuses them; the port does those sums the same way.
- The port follows the generated loop layer's halo rules: how far each loop runs and
  which fields it leaves stale.

`--reference-order` runs shared writes and sums in the Fortran's order; the tests use
it. Without it, threaded and GPU loops sum in their own order and differ from the
Fortran in the last bits (about 1e-7 relative for `gravity_wave`), as LFRic's own
serial and OpenMP builds differ from each other.

## Build and run

The code is divided as the Fortran's repositories are: `lfric_apps` (this folder: the
models, the UM physics, the interfaces to the physics libraries, the tests and the Fortran
reference), `lfric_core`, and the physics libraries `jules`, `socrates`, `ukca` and
`casim`. In `elf-rick` all six are folders side by side, which is where the build looks for
them (`../lfric_core`, `../jules`, ...). To use a copy somewhere else, set `LFRIC_CORE_DIR`,
`LFRIC_JULES_DIR`, `LFRIC_SOCRATES_DIR`, `LFRIC_UKCA_DIR` or `LFRIC_CASIM_DIR`.

Needs a C++20 compiler, CMake 3.25 or later, Ninja, MPI and the NetCDF C library.
Kokkos 5.3.0 and Catch2 3.8.1 are downloaded if not installed. File output needs XIOS
(`reference/src/xios-par`); without it the port builds without file output.

```bash
git clone https://github.com/wiggyoats/elf-rick.git
cd elf-rick/lfric_apps
cmake --preset release && cmake --build --preset release && ctest --preset release
```

(Each folder can also be a repository of its own. Then `dependencies.yaml` pins the commit of
the others, in the format of the Fortran's file, and `tools/fetch_dependencies.py` clones them
beside this one.)

Run an app from a directory holding `configuration.nml` and its mesh:

```bash
OMP_NUM_THREADS=1 mpirun -n 6 <lfric_apps>/build/release/gungho_model configuration.nml
```

`TESTING.md` has the other presets, the GPU build, and how the Fortran reference is
built (`reference/scripts`).

## Layout

The folders and what depends on what follow the Fortran. `lfric_apps` uses all the
others; the physics libraries use only `lfric_core`, and what they need from the model
that hosts them is declared in their `host/` folder and defined here.

- `lfric_core`: `infrastructure/` (meshes, function spaces, fields, halo exchange, the
  loop layer that replaces PSyclone's generated code), `components/` (driver, XIOS
  output, the shared finite-element science), `applications/simple_diffusion`, and
  `support/`, the port's support library: the ported glibc libm and gfortran runtime
  routines, the Fortran helpers of the translated physics, and the `kcap` harness.
- `lfric_apps` (this folder): `applications/` (`gungho_model`, which runs both the
  dynamical core and `lfric_atm`, and `gravity_wave`), `science/gungho` (the dynamics),
  `science/physics_schemes` (the UM physics, CoMorph, the HOC boundary layer, the
  stochastic physics and the `f2c` translator), `interfaces/` (the physics kernels and the
  glue to JULES, SOCRATES, UKCA and CASIM), `tests/`, `tools/`, and `reference/`: the
  Fortran side: build scripts, configurations, meshes and the Fortran runs the tests
  compare against. `compare.py`, `compare_nc.sh`: compare a port run with a Fortran run.
- `jules`, `socrates`, `ukca`, `casim`: the physics libraries, each in `<name>/<name>/`.

About 374,000 lines of C++ in all, most of it the `lfric_atm` physics. About 165,000 of them are in
files that the port's `f2c` tool translated or drafted from the Fortran.

Documents:

- `TESTING.md`: how the port is checked, and the results in detail.
- `ATM_SUITE_ROADMAP.md`: each `lfric_atm` configuration, what runs and what is left.
- `ATM_PLAN.md`: how the `lfric_atm` Fortran reference is built, and its first cases.
- `JOURNAL.md`: the working log, in order, including what went wrong.
- `UPSTREAM_ISSUES.md`: problems found in the Fortran.
- `BENCHMARKING.md`: how to benchmark against the Fortran on an HPC system.
- `SUITE_STATUS.md`, `OPTION_AUDIT.md`, `DIAGNOSTIC_AUDIT.md`: what still stops each task of the
  suite, and what the port does with every namelist option and every diagnostic.
- `PSY_REMAINING.md`: the loops still written by hand, outside the loop layer.
