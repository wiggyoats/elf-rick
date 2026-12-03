#pragma once
#include <cstdint>

namespace lfric::physics {

// pc2_homogeneous_kernel_mod: pc2_homogeneous_code (arguments as the Fortran).
void pc2_homogeneous_code(int32_t nlayers, const double* mv_wth, const double* ml_wth, const double* cfl_wth,
                          const double* cff_wth, const double* bcf_wth, const double* theta_wth,
                          const double* exner_wth, const double* exner_earlier_wth,
                          const double* dtheta_forcing_wth, const double* dqv_forcing_wth,
                          const double* dqcl_forcing_wth, double* dtheta_inc_wth, double* dqv_inc_wth,
                          double* dqcl_inc_wth, double* dcfl_inc_wth, double* dbcf_inc_wth, double dt,
                          int32_t ndf_wth, int32_t undf_wth, const int32_t* map_wth);

}  // namespace lfric::physics
