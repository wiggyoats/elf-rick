// glomap_clim_calc_md_mdt_nd_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void glomap_clim_calc_md_mdt_nd(int n_points, int ncp, int i_glomap_clim_setup_in, double* p_theta_levels_1d_p, double* t_theta_levels_1d_p, double* gc_nd_nuc_sol_1d_p, double* gc_nuc_sol_su_1d_p, double* gc_nuc_sol_oc_1d_p, double* gc_nd_ait_sol_1d_p, double* gc_ait_sol_su_1d_p, double* gc_ait_sol_bc_1d_p, double* gc_ait_sol_oc_1d_p, double* gc_nd_acc_sol_1d_p, double* gc_acc_sol_su_1d_p, double* gc_acc_sol_bc_1d_p, double* gc_acc_sol_oc_1d_p, double* gc_acc_sol_ss_1d_p, double* gc_acc_sol_du_1d_p, double* gc_nd_cor_sol_1d_p, double* gc_cor_sol_su_1d_p, double* gc_cor_sol_bc_1d_p, double* gc_cor_sol_oc_1d_p, double* gc_cor_sol_ss_1d_p, double* gc_cor_sol_du_1d_p, double* gc_nd_ait_ins_1d_p, double* gc_ait_ins_bc_1d_p, double* gc_ait_ins_oc_1d_p, double* gc_nd_acc_ins_1d_p, double* gc_acc_ins_du_1d_p, double* gc_nd_cor_ins_1d_p, double* gc_cor_ins_du_1d_p, double* nd_p, double* md_p, double* mdt_p);

}  // namespace lfric::physics::uk
