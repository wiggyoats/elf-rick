// ls_arcld (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void ls_arcld(double* p_layer_centres_p, double* rhcrit_p, double* p_layer_boundaries_p, int rhc_row_length, int rhc_rows, int bl_levels, int levels_per_level, int large_levels, double* fv_cos_theta_latitude_p, int* ntml_p, lg* cumulus_p, lg l_mixing_ratio, double* qcf_latest_p, double* t_latest_p, double* q_latest_p, double* qcl_latest_p, double* area_cloud_fraction_p, double* bulk_cloud_fraction_p, double* cloud_fraction_liquid_p, double* cloud_fraction_frozen_p, int& error_code);

}  // namespace lfric::physics::hoc
