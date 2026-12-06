// spherical_trans_coeff (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"
#include "physics/socrates/def_ss_prop.hpp"

namespace lfric::physics {

void spherical_trans_coeff(int n_profile, int n_layer, int n_cloud_top, str_ss_prop& ss_prop, strsphgeo& sph);

}  // namespace lfric::physics
