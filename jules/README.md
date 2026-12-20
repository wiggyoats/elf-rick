# Elfric JULES

JULES, the land surface model, in C++/Kokkos, as the UM's physics runs it inside LFRic (the routines the
lfric_atm configurations reach; most of them translated from the Fortran by the port's f2c tool).

It depends only on lfric_core. What it reads from the model that hosts it (the UM's planet and water constants,
the time step, `qsat`) is declared in `jules/host/` and defined by lfric_apps, which checks at compile time that
the constants JULES keeps copies of equal its own.

This is part of Elfric, an independent, personal C++20/Kokkos port of the Met Office's LFRic atmosphere model,
checked bit for bit against the unmodified Fortran. It is not affiliated with or endorsed by the Met Office. The
repositories follow the Fortran's: lfric_core, lfric_apps, and the physics libraries JULES, SOCRATES, UKCA and
CASIM. lfric_apps builds the models and holds the tests, the Fortran reference and the journal; its
`dependencies.yaml` pins the commit of each of the others, and its README says how to build them together.

Licence: BSD 3-Clause, as the codes it is derived from (`LICENCE`).
