# Elfric: the Met Office LFRic model in C++ and Kokkos

A port of the Met Office's LFRic atmosphere model from Fortran and PSyclone to C++20 and Kokkos. It is
checked **bit for bit** against the unmodified Fortran: every number in the logs and every checksum, run
by run, on the same number of processes.

It covers LFRic's dynamical core and most of the full atmosphere model, `lfric_atm`, with the UM physics,
JULES, SOCRATES, CASIM and UKCA. It runs on CPUs (MPI and OpenMP) and on an NVIDIA GPU (CUDA).

This is an independent, personal project, not affiliated with or endorsed by the Met Office. Most of the
code was written by AI coding agents, so do not take it on trust: what stands behind it is the comparison
with the Fortran, which anyone can repeat.

## Where it stands (December 2026)

| | Result |
|---|---|
| CPU tests | 773 of 773 pass |
| GPU tests (RTX 3070, 8 GB) | 776 of 792 pass. The other 16 need more layers than the default CUDA build allows, or more memory than the card has; all 16 pass with `-DLFRIC_DYNAMIC_COLUMN_SCRATCH=ON` |
| Applications | `simple_diffusion`, `gravity_wave`, `gungho_model` and `lfric_atm` |
| `lfric_atm` | every single-column task of the Met Office's rose-stem suite; the global and regional science configurations at low resolution, mostly on stand-in input data |

What it does **not** show:

- **No performance claim.** The test cases are small (C12 to C48) and the Fortran reference is a debug
  build. A fair comparison on an HPC system has not been made
  ([how to make one](lfric_apps/BENCHMARKING.md)).
- **No scaling result.** Everything ran on one 8-core machine.
- **Little real input data.** Of the Met Office's own data, only one C12 start dump and the aerosol radiation
  tables were available. The other global and regional cases start from an analytic state, and all
  ancillaries and boundary files are stand-ins in the same formats.
- **Bit for bit means against the Fortran built on the same machine.** The Fortran's own last bits change
  with the CPU and the maths library.

[lfric_apps/README.md](lfric_apps/README.md) has the full status and its limits.

## Build and test

Needs a C++20 compiler, CMake 3.25 or later, Ninja, MPI and the NetCDF C library. Kokkos 5.3.0 and Catch2
3.8.1 are downloaded if they are not installed.

```bash
git clone https://github.com/wiggyoats/elf-rick.git
cd elf-rick/lfric_apps
cmake --preset release
cmake --build --preset release
ctest --preset release
```

On the reference machine this takes about 6 minutes to build and 13 to test. A fresh clone runs 220 tests, all
passing, among them the dynamical core against the Fortran's own output. It skips 317, with the reason, because
their input is not in the repository. With XIOS and the Met Office's public sources in place, 352 run and 185 are
skipped: they need Met Office data that is not included here, or files made by the Fortran
([details](lfric_apps/TESTING.md#what-a-fresh-clone-runs)). The full 773 run only on the reference machine.

On another CPU, expect a few differences in the last bits: the Fortran's own results change there too.

[TESTING.md](lfric_apps/TESTING.md) has the GPU build, the other presets, and how the Fortran reference is
built.

## Where to look

The folders follow the Fortran's repositories.

| Folder | What it holds |
|---|---|
| [`lfric_core`](lfric_core) | meshes, function spaces, fields, halo exchange, and the loop layer that replaces PSyclone's generated code |
| [`lfric_apps`](lfric_apps) | the models, the dynamics, the UM physics, the tests, and the Fortran runs they compare against |
| [`jules`](jules), [`socrates`](socrates), [`ukca`](ukca), [`casim`](casim) | the physics libraries |

Good places to start reading:

- the loop layer: [`lfric_core/infrastructure`](lfric_core/infrastructure)
- the time step: [`semi_implicit.cpp`](lfric_apps/applications/gungho_model/semi_implicit.cpp)
- how a physics kernel is checked against calls captured from the Fortran:
  [`kcap.hpp`](lfric_core/support/kcap.hpp)
- glibc's maths routines ported so that a GPU gives the CPU's bits:
  [`glibc_libm.hpp`](lfric_core/support/glibc_libm.hpp)

Documents:

- [UPSTREAM_ISSUES.md](lfric_apps/UPSTREAM_ISSUES.md): possible defects in the Fortran, found on the way,
  with evidence
- [ATM_SUITE_ROADMAP.md](lfric_apps/ATM_SUITE_ROADMAP.md): each `lfric_atm` configuration, what runs and
  what is left
- [JOURNAL.md](lfric_apps/JOURNAL.md): the working log, including what went wrong

## Licence

BSD 3-Clause, like LFRic, from which it is derived (Crown Copyright, Met Office). The exception is the maths
routines ported from the GNU C Library, which are under the LGPL 2.1 or later. See [LICENCE](LICENCE).
