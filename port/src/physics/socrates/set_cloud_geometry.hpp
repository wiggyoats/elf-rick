// set_cloud_geometry (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void set_cloud_geometry(int n_profile, int n_layer, lg l_global_cloud_top, double* w_cloud_p, int& n_cloud_top, int* n_cloud_profile_p, int* i_cloud_profile_p, int nd_profile, int nd_layer, int id_ct);

}  // namespace lfric::physics
