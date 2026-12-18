// glomap_clim_interface_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void glomap_clim_interface(int n_points, int i_glomap_clim_setup, lg rad_this_tstep, lg l_radaer, double act_radius, double* p_theta_levels_1d_p, double* t_theta_levels_1d_p, double* gc_nd_nuc_sol_1d_p, double* gc_nuc_sol_su_1d_p, double* gc_nuc_sol_om_1d_p, double* gc_nd_ait_sol_1d_p, double* gc_ait_sol_su_1d_p, double* gc_ait_sol_bc_1d_p, double* gc_ait_sol_om_1d_p, double* gc_nd_acc_sol_1d_p, double* gc_acc_sol_su_1d_p, double* gc_acc_sol_bc_1d_p, double* gc_acc_sol_om_1d_p, double* gc_acc_sol_ss_1d_p, double* gc_acc_sol_du_1d_p, double* gc_nd_cor_sol_1d_p, double* gc_cor_sol_su_1d_p, double* gc_cor_sol_bc_1d_p, double* gc_cor_sol_om_1d_p, double* gc_cor_sol_ss_1d_p, double* gc_cor_sol_du_1d_p, double* gc_nd_ait_ins_1d_p, double* gc_ait_ins_bc_1d_p, double* gc_ait_ins_om_1d_p, double* gc_nd_acc_ins_1d_p, double* gc_acc_ins_du_1d_p, double* gc_nd_cor_ins_1d_p, double* gc_cor_ins_du_1d_p, double* rhcrit_1d_p, double* q_1d_p, double* qcf_1d_p, double* cloud_liq_frac_1d_p, double* cloud_blk_frac_1d_p, double* cdnc_1d_p, double* drydp_p, double* wetdp_p, double* rhopar_p, double* pvol_wat_p, double* pvol_p);

}  // namespace lfric::physics::uk
