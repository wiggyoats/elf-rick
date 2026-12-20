// casim_ice_act_kernel_mod (CASIM)
#pragma once

#include <cstdint>

namespace lfric::physics {

void casim_ice_act_code(int32_t nlayers, const double* dms_conv, double* ni_mphys, const double* theta,
                        const double* exner, const double* rho, const double* cf_fro, int32_t ndf_wth,
                        int32_t undf_wth, const int32_t* map_wth);

}  // namespace lfric::physics
