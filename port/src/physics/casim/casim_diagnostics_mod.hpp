// casim_diagnostics_mod (diagnostics/casim_diagnostics_mod.f90): only the public flag the kernel uses.
// In the Fortran ls_graup_3d_flag is set by initialise_diags_for_casim (init_diag on the
// microphysics__ls_graup_3d field: true when that diagnostic is requested) and is otherwise
// uninitialised. Mirrored here with default false; set it from the integration code if needed.
#pragma once

namespace casim_diagnostics_mod {
inline bool ls_graup_3d_flag = false;
}  // namespace casim_diagnostics_mod
