// overlap_coupled (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void overlap_coupled(int n_profile, int n_layer, int n_cloud_top, double* w_cloud_p, double* w_free_p, int n_region, int* type_region_p, double* frac_region_p, double* p_p, int i_cloud, double* cloud_overlap_p, int nd_profile, int nd_layer, int nd_overlap_coeff, int nd_region, int id_ct, double dp_corr_strat, double dp_corr_conv, double* tot_cloud_cover_p);

}  // namespace lfric::physics
