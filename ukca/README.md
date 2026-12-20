# Elfric UKCA

UKCA, the chemistry and aerosol model (GLOMAP-mode aerosol and RADAER), in C++/Kokkos, as far as the
lfric_atm configurations reach it, translated from the Fortran by the port's f2c tool (`ukca/f2c`).

It depends only on lfric_core. What it needs from the model that hosts it (the UM's constants, grid bounds and
spacing, print level, `qsat`, and the callbacks the Fortran's UKCA API declares) is declared in `ukca/host/` and
in the declaration-only headers of `ukca/`, and defined by lfric_apps.

This is part of Elfric, an independent, personal C++20/Kokkos port of the Met Office's LFRic atmosphere model,
checked bit for bit against the unmodified Fortran. It is not affiliated with or endorsed by the Met Office. The
repositories follow the Fortran's: lfric_core, lfric_apps, and the physics libraries JULES, SOCRATES, UKCA and
CASIM. lfric_apps builds the models and holds the tests, the Fortran reference and the journal; its
`dependencies.yaml` pins the commit of each of the others, and its README says how to build them together.

Licence: BSD 3-Clause, as the codes it is derived from (`LICENCE`).
