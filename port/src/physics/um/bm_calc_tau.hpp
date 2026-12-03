// bm_calc_tau (UM large_scale_cloud/bm_calc_tau.f90): time scales for the bimodal cloud scheme.
#pragma once

namespace lfric::physics {

// Arrays are Fortran (i, 1, k) with i fastest: element (i,k) at [(i-1) + row_length*(k-1)]
// (levels 0..nlayers for p_theta_levels at [(i-1) + row_length*k]). elm is (i, 1:bl_levels).
// Requires the module state to be initialised (see bm_tau.cpp's runner).
void bm_calc_tau(int row_length, int nlayers, const double* q, const double* theta, const double* exner_theta,
                 const double* qcf, int bl_levels, const double* cff, const double* p_theta_levels,
                 const double* bl_w_var, const double* elm, const double* mix_len_bm, const double* rho_dry,
                 const double* rho_moist, const double* icenumber, const double* snownumber, double* tau_dec,
                 double* tau_hom, double* tau_mph, const double* qcf2);

}  // namespace lfric::physics
