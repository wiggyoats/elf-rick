// mym_length (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void mym_length(int row_length, int rows, int halo_i, int halo_j, int bl_levels, double* qke_p, double* z_uv_p, double* z_tq_p, double* dbdz_p, double* delta_smag_p, double* r_mosurf_p, double* fb_surf_p, double* qkw_p, double* el_p);

}  // namespace lfric::physics::hoc
