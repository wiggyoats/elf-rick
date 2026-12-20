// albpft_jls_mod (JULES)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void albpft(lg l_getprofile, int land_pts, int ilayers, int albpft_call, int* surft_pts_p, int* surft_index_p, double* cosz_gb_p, double* lai_physical_p, double* albudir_p, double* albudif_p, double* alb_type_p, double* fapar_dir_p, double* fapar_dif_p, double* fapar_dir2dif_p, double* fapar_dif2dif_p, double* fapar_dir2dir_p, double* fsun_p, double* albobs_scaling_surft_p);

}  // namespace lfric::physics
