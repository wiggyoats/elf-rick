# Elfric SOCRATES

SOCRATES, the radiative transfer code, in C++/Kokkos (the routines the lfric_atm configurations reach).

It depends only on lfric_core. The host model (lfric_apps) sets its one run-time constant, `rad_ccf::repsilon`.

This is part of Elfric, an independent, personal C++20/Kokkos port of the Met Office's LFRic atmosphere model,
checked bit for bit against the unmodified Fortran. It is not affiliated with or endorsed by the Met Office. The
repositories follow the Fortran's: lfric_core, lfric_apps, and the physics libraries JULES, SOCRATES, UKCA and
CASIM. lfric_apps builds the models and holds the tests, the Fortran reference and the journal; its
`dependencies.yaml` pins the commit of each of the others, and its README says how to build them together.

Licence: BSD 3-Clause, as the codes it is derived from (`LICENCE`).
