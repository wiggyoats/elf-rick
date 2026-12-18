#pragma once
#include <cstdint>

namespace lfric::physics {

// lsp_prognostic_tnuc_kernel_mod: lsp_prognostic_tnuc_code (arguments as the Fortran). The ice nucleation
// temperature from the insoluble accumulation and coarse GLOMAP dust number (l_ukca_dust, the only dust option
// the Fortran sets without CASIM).
void lsp_prognostic_tnuc_code(int32_t nlayers, int32_t seg_len, const double* n_acc_ins, const double* n_cor_ins,
                              const double* theta_in_wth, const double* exner_in_wth, double* tnuc,
                              int32_t ndf_wth, int32_t undf_wth, const int32_t* map_wth);

}  // namespace lfric::physics
