// ukca_activate (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_activate(int row_length, int rows, int model_levels, int bl_levels, int kbdim, int n_mode_tracers, int n_mode_diags, int nwbins, double* p_theta_levels_p, double* t_theta_levels_p, double* q_p, double* qsvp_p, double* bl_tke_p, double* vertvel_p, double* liq_cloud_frac_p, double* cloud_liq_water_p, double* cdncflag_p, double* n_activ_sum_p, double* cdncwt_p, double* mode_tracers_p, double* mode_diags_p, glomap_variables_type& glomap_variables_local);
void ukca_activate_calc_zn_zxtm1(int row_length, int rows, int model_levels, int kbdim, int n_mode_tracers, double* mode_tracers_p, double* zaird_p, int ncp, lg* mode_p, int topmode, lg* component_p, double* zn_p, double* zxtm1_p);
void ukca_activate_calc_zrdry(int row_length, int rows, int model_levels, int kbdim, lg* mode_p, int topmode, double* zrdry_p);
void ukca_activate_calc_updraft_velocity(int row_length, int rows, int model_levels, int bl_levels, double* bl_tke_p, double* sigw_p);

}  // namespace lfric::physics::uk
