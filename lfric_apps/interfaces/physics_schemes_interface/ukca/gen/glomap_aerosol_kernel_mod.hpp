// glomap_aerosol_kernel_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void glomap_aerosol_code(int nlayers, lg rad_this_tstep, double* theta_in_wth_p, double* exner_in_wth_p, double* cf_bulk_p, double* cf_liquid_p, double* m_v_p, double* m_cf_p, double* n_nuc_sol_p, double* nuc_sol_su_p, double* nuc_sol_om_p, double* n_ait_sol_p, double* ait_sol_su_p, double* ait_sol_bc_p, double* ait_sol_om_p, double* n_acc_sol_p, double* acc_sol_su_p, double* acc_sol_bc_p, double* acc_sol_om_p, double* acc_sol_ss_p, double* n_cor_sol_p, double* cor_sol_su_p, double* cor_sol_bc_p, double* cor_sol_om_p, double* cor_sol_ss_p, double* n_ait_ins_p, double* ait_ins_bc_p, double* ait_ins_om_p, double* n_acc_ins_p, double* acc_ins_du_p, double* n_cor_ins_p, double* cor_ins_du_p, double* drydp_ait_sol_p, double* drydp_acc_sol_p, double* drydp_cor_sol_p, double* drydp_ait_ins_p, double* drydp_acc_ins_p, double* drydp_cor_ins_p, double* wetdp_ait_sol_p, double* wetdp_acc_sol_p, double* wetdp_cor_sol_p, double* rhopar_ait_sol_p, double* rhopar_acc_sol_p, double* rhopar_cor_sol_p, double* rhopar_ait_ins_p, double* rhopar_acc_ins_p, double* rhopar_cor_ins_p, double* pvol_wat_ait_sol_p, double* pvol_wat_acc_sol_p, double* pvol_wat_cor_sol_p, double* pvol_su_ait_sol_p, double* pvol_bc_ait_sol_p, double* pvol_om_ait_sol_p, double* pvol_su_acc_sol_p, double* pvol_bc_acc_sol_p, double* pvol_om_acc_sol_p, double* pvol_ss_acc_sol_p, double* pvol_su_cor_sol_p, double* pvol_bc_cor_sol_p, double* pvol_om_cor_sol_p, double* pvol_ss_cor_sol_p, double* pvol_bc_ait_ins_p, double* pvol_om_ait_ins_p, double* pvol_du_acc_ins_p, double* pvol_du_cor_ins_p, double* cloud_drop_no_conc_p, int ndf_wth, int undf_wth, int* map_wth_p);

}  // namespace lfric::physics::uk
