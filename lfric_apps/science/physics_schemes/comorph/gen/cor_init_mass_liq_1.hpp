// cor_init_mass_liq_1 (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void cor_init_mass_liq_1(int n_points, int n_points_super, int nc_up, int* index_ic_up_p, int nc_dn, int* index_ic_dn_p, float* frac_r_k_p, float* layer_mass_k_p, float* q_cl_loc_k_p, float* cp_tot_p, float* l_con_p, float* dqsatdt_p, float* dqsatdt_t_p, float* fields_par_up_p, float* fields_par_dn_p, float* pert_tl_up_t_p, float* pert_qt_up_t_p, float* pert_tl_dn_t_p, float* pert_qt_dn_t_p, float* grid_km1_p, float* grid_k_p, float* grid_kp1_p, float* fields_km1_p, float* fields_kp1_p, float* init_mass_up_t_p, float* init_mass_dn_t_p, float* imp_coef_p);

}  // namespace lfric::physics::cm
