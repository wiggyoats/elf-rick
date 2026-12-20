// ukca_ddepctl (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_ddepctl(int row_length, int rows, int bl_levels, int ntype, int npft, int land_points, int* land_index_p, int* tile_pts_p, int* tile_index_p, double timestep, double* sinlat_p, V2<double> frac_types_v, double* t_surf_p, double* p_surf_p, double* dzl_p, double* zbl_p, double* surf_hf_p, double* u_s_p, double* rh_p, double* stcon_p, double* soilmc_lp_p, double* fland_p, double* seaice_frac_p, double* laift_lp_p, double* canhtft_lp_p, double* z0tile_lp_p, double* t0tile_lp_p, int* nlev_with_ddep_p, double* zdryrt_p, int len_stashwork, double* stashwork_p);

}  // namespace lfric::physics::uk
