// ukca_chemistry_setup (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_chemistry_setup(int row_length, int rows, int model_levels, int theta_field_size, int bl_levels, int ntracers, int ntype, int npft, int len_stashwork, int i_month, int i_day_number, int i_hour, int land_points, int* land_index_p, int* tile_pts_p, int* tile_index_p, int& istore_h2so4, int* nlev_with_ddep_p, double r_minute, double secs_per_step, double* latitude_p, double* longitude_p, double* sinlat_p, double* tanlat_p, double* temp_p, double* pres_p, double* rh_p, double* p_layer_boundaries_p, double* t_surf_p, double* dzl_p, double* u_s_p, double* z0m_p, double* drain_p, double* crain_p, double* frac_types_p, double* seaice_frac_p, double* stcon_p, double* surf_hf_p, double* soilmc_lp_p, double* fland_p, double* laift_lp_p, double* canhtft_lp_p, double* z0tile_lp_p, double* t0tile_lp_p, double* zbl_p, double* h_plus_p, double* zdryrt_p, double* zwetrt_p, double* tracer_p, double* stashwork_p, lg firstcall);

}  // namespace lfric::physics::uk
