// casim_activate_kernel_mod (CASIM)
#pragma once

#include <cstdint>

namespace lfric::physics {

void casim_activate_code(int32_t nlayers, const double* m_cl, const double* cf_liq,
                         const double* height_wth, double* nl_mphys, int32_t ndf_wth, int32_t undf_wth,
                         const int32_t* map_wth, bool droplet_tpr, double ndrop_surf_local, double z_surf);

}  // namespace lfric::physics
