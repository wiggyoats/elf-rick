// aggregate_cloud (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void aggregate_cloud(int& ierr, int n_profile, int n_layer, int n_cloud_top, int i_cloud, int i_cloud_representation, int n_cloud_type, double* frac_cloud_p, int* i_region_cloud_p, double* frac_region_p, int nd_profile, int nd_layer, int nd_cloud_type, int nd_region, int id_ct);

}  // namespace lfric::physics
