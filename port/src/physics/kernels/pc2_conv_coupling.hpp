#pragma once
#include <cstdint>

namespace lfric::physics {

// pc2_conv_coupling_kernel_mod: pc2_conv_coupling_code (arguments as the Fortran; DOMAIN kernel).
void pc2_conv_coupling_code(int32_t nlayers, int32_t seg_len, const double* theta_wth, const double* mv_wth,
                            const double* ml_wth, const double* cfl_wth, const double* cff_wth,
                            const double* bcf_wth, const double* exner_wth, const double* pressure_inc_env,
                            double* dt_conv_wth, double* dmv_conv_wth, double* dmcl_conv_wth,
                            double* dcfl_conv_wth, double* dcff_conv_wth, double* dbcf_conv_wth, double dt,
                            int32_t ndf_wth, int32_t undf_wth, const int32_t* map_wth);

}  // namespace lfric::physics
