#pragma once
#include <cstdint>

namespace lfric::physics {

// The GLOMAP modes glomap_ccn_diag_code sums over, in its order: aitken, accumulation and coarse soluble, then insoluble.
inline constexpr int glomap_ccn_modes = 6;

// glomap_ccn_diag_kernel_mod: glomap_ccn_diag_code for one cell. The arguments are the Fortran's, with the per-mode ones (sigmag, number
// mixing ratio, dry diameter) as arrays over the modes; a diagnostic that was not requested (the Fortran's empty field) is a null pointer.
void glomap_ccn_diag_code(int32_t nlayers, double* ccn_number_conc_3nm, double* ccn_number_conc_30nm, double* ccn_number_conc_50nm,
                          double* mconc_du_acc_ins, double* mconc_du_cor_ins, double rd, const double* sigmag, const double* rho_in_wth,
                          const double* const* number, const double* const* drydp, const double* acc_ins_du, const double* cor_ins_du,
                          const int32_t* map_wth);

}  // namespace lfric::physics
