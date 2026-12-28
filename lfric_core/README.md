# Elfric lfric_core

LFRic's infrastructure in C++/Kokkos: namelists, meshes, partitions, function spaces, fields, halo exchanges
and the loop layer that replaces PSyclone's generated code (`infrastructure/`); the driver and XIOS output
(`components/driver`, `components/lfric-xios`); the finite-element science that the applications share
(`components/science`: kernels, operators, solvers, builtins); the `simple_diffusion` application.

`support/` is the port's own support library, which every other repository uses and the Fortran has no
counterpart for: the ported glibc libm routines (so a GPU gives the CPU's bits), the gfortran runtime routines
(`random_number`, formatted output, `MATMUL`), the Fortran array and intrinsic helpers of the translated
physics, the allocators, and `kcap`, the harness that checks a kernel against calls captured from the Fortran.
It is a folder of lfric_core and a small object library (`lfric_support`) rather than a seventh repository:
everything else depends on it, as everything depends on lfric_core, so a separate repository would only add a
pin to keep in step.

Built by lfric_apps (as a subdirectory). On its own: `cmake -B build && cmake --build build` builds the library
and `simple_diffusion`.

This is part of Elfric, an independent, personal C++20/Kokkos port of the Met Office's LFRic atmosphere model,
checked bit for bit against the unmodified Fortran. It is not affiliated with or endorsed by the Met Office. The
repositories follow the Fortran's: lfric_core, lfric_apps, and the physics libraries JULES, SOCRATES, UKCA and
CASIM. lfric_apps builds the models and holds the tests, the Fortran reference and the journal; its
`dependencies.yaml` pins the commit of each of the others, and its README says how to build them together.

Licence: BSD 3-Clause, as the codes it is derived from, except the routines ported from the GNU C Library
(`support/glibc_libm*.hpp`), which are under the LGPL 2.1 or later (`LICENCE`, `LICENCE.LGPL-2.1`).
