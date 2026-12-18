// ukca_add_emiss_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_add_emiss(int row_length, int rows, int model_levels, int bl_levels, int n_tracers, int iyear, int imonth, int iday, int ihour, double timestep, double* longitude_p, double* r_theta_levels_p, double* r_rho_levels_p, double* rel_humid_frac_p, double* plumeria_height_p, double* p_theta_levels_p, double* t_theta_levels_p, double* theta_p, double* q_p, double* qcl_p, double* qcf_p, double* exner_rho_levels_p, double* rho_r2_p, int* kent_p, int* kent_dsc_p, double* rhokh_rdz_p, double* dtrdz_p, double* we_lim_p, double* t_frac_p, double* zrzi_p, double* we_lim_dsc_p, double* t_frac_dsc_p, double* zrzi_dsc_p, double* ml_depth_p, double* zhsc_p, double* z_half_p, double* surf_area_p, double* mass_p, double* tracers_p, int len_stashwork50, double* stashwork50_p);

}  // namespace lfric::physics::uk
