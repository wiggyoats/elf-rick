// smith_kernel_mod (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void smith_code(int nlayers, int seg_len, double* theta_in_wth_p, double* exner_in_w3_p, double* exner_in_wth_p, double* rh_crit_wth_p, int* ntml_2d_p, int* cumulus_2d_p, double* m_v_p, double* m_cl_p, double* m_cf_p, double* cf_area_p, double* cf_ice_p, double* cf_liq_p, double* cf_bulk_p, double* theta_inc_p, int ndf_wth, int undf_wth, int* map_wth_p, int ndf_w3, int undf_w3, int* map_w3_p, int ndf_2d, int undf_2d, int* map_2d_p);

}  // namespace lfric::physics::hoc
