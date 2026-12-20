# Elfric CASIM

CASIM, the cloud microphysics scheme, in C++/Kokkos.

It depends only on lfric_core. The UM routine it calls inside the UM (`lsp_sedim_eulexp`) is declared in
`casim/host/` and defined by lfric_apps.

This is part of Elfric, an independent, personal C++20/Kokkos port of the Met Office's LFRic atmosphere model,
checked bit for bit against the unmodified Fortran. It is not affiliated with or endorsed by the Met Office. The
repositories follow the Fortran's: lfric_core, lfric_apps, and the physics libraries JULES, SOCRATES, UKCA and
CASIM. lfric_apps builds the models and holds the tests, the Fortran reference and the journal; its
`dependencies.yaml` pins the commit of each of the others, and its README says how to build them together.

Licence: BSD 3-Clause, as the codes it is derived from (`LICENCE`).
