// glomap_clim_calc_md_mdt_nd_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/glomap_clim_calc_md_mdt_nd_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/gen/glomap_clim_calc_aird_mod.hpp"
#include "physics/ukca/gen/get_gc_aerosol_fields_1d_mod.hpp"
#include "physics/ukca/gen/glomap_clim_pop_md_mdt_nd_mod.hpp"

namespace lfric::physics::uk {

// glomap_clim_calc_md_mdt_nd (glomap_clim_calc_md_mdt_nd_mod.f90 lines 44-195)
void glomap_clim_calc_md_mdt_nd(int n_points, int ncp, int i_glomap_clim_setup_in, double* p_theta_levels_1d_p, double* t_theta_levels_1d_p, double* gc_nd_nuc_sol_1d_p, double* gc_nuc_sol_su_1d_p, double* gc_nuc_sol_oc_1d_p, double* gc_nd_ait_sol_1d_p, double* gc_ait_sol_su_1d_p, double* gc_ait_sol_bc_1d_p, double* gc_ait_sol_oc_1d_p, double* gc_nd_acc_sol_1d_p, double* gc_acc_sol_su_1d_p, double* gc_acc_sol_bc_1d_p, double* gc_acc_sol_oc_1d_p, double* gc_acc_sol_ss_1d_p, double* gc_acc_sol_du_1d_p, double* gc_nd_cor_sol_1d_p, double* gc_cor_sol_su_1d_p, double* gc_cor_sol_bc_1d_p, double* gc_cor_sol_oc_1d_p, double* gc_cor_sol_ss_1d_p, double* gc_cor_sol_du_1d_p, double* gc_nd_ait_ins_1d_p, double* gc_ait_ins_bc_1d_p, double* gc_ait_ins_oc_1d_p, double* gc_nd_acc_ins_1d_p, double* gc_acc_ins_du_1d_p, double* gc_nd_cor_ins_1d_p, double* gc_cor_ins_du_1d_p, double* nd_p, double* md_p, double* mdt_p) {
  using ukca_config_specification_mod::glomap_variables_climatology;
  using ukca_mode_setup::nmodes;
  V1<double> p_theta_levels_1d{p_theta_levels_1d_p, 1};
  V1<double> t_theta_levels_1d{t_theta_levels_1d_p, 1};
  V1<double> gc_nd_nuc_sol_1d{gc_nd_nuc_sol_1d_p, 1};
  V1<double> gc_nuc_sol_su_1d{gc_nuc_sol_su_1d_p, 1};
  V1<double> gc_nuc_sol_oc_1d{gc_nuc_sol_oc_1d_p, 1};
  V1<double> gc_nd_ait_sol_1d{gc_nd_ait_sol_1d_p, 1};
  V1<double> gc_ait_sol_su_1d{gc_ait_sol_su_1d_p, 1};
  V1<double> gc_ait_sol_bc_1d{gc_ait_sol_bc_1d_p, 1};
  V1<double> gc_ait_sol_oc_1d{gc_ait_sol_oc_1d_p, 1};
  V1<double> gc_nd_acc_sol_1d{gc_nd_acc_sol_1d_p, 1};
  V1<double> gc_acc_sol_su_1d{gc_acc_sol_su_1d_p, 1};
  V1<double> gc_acc_sol_bc_1d{gc_acc_sol_bc_1d_p, 1};
  V1<double> gc_acc_sol_oc_1d{gc_acc_sol_oc_1d_p, 1};
  V1<double> gc_acc_sol_ss_1d{gc_acc_sol_ss_1d_p, 1};
  V1<double> gc_acc_sol_du_1d{gc_acc_sol_du_1d_p, 1};
  V1<double> gc_nd_cor_sol_1d{gc_nd_cor_sol_1d_p, 1};
  V1<double> gc_cor_sol_su_1d{gc_cor_sol_su_1d_p, 1};
  V1<double> gc_cor_sol_bc_1d{gc_cor_sol_bc_1d_p, 1};
  V1<double> gc_cor_sol_oc_1d{gc_cor_sol_oc_1d_p, 1};
  V1<double> gc_cor_sol_ss_1d{gc_cor_sol_ss_1d_p, 1};
  V1<double> gc_cor_sol_du_1d{gc_cor_sol_du_1d_p, 1};
  V1<double> gc_nd_ait_ins_1d{gc_nd_ait_ins_1d_p, 1};
  V1<double> gc_ait_ins_bc_1d{gc_ait_ins_bc_1d_p, 1};
  V1<double> gc_ait_ins_oc_1d{gc_ait_ins_oc_1d_p, 1};
  V1<double> gc_nd_acc_ins_1d{gc_nd_acc_ins_1d_p, 1};
  V1<double> gc_acc_ins_du_1d{gc_acc_ins_du_1d_p, 1};
  V1<double> gc_nd_cor_ins_1d{gc_nd_cor_ins_1d_p, 1};
  V1<double> gc_cor_ins_du_1d{gc_cor_ins_du_1d_p, 1};
  V2<double> nd{nd_p, 1, (n_points), 1, (nmodes)};
  V3<double> md{md_p, 1, (n_points), 1, (nmodes), 1, (ncp)};
  V2<double> mdt{mdt_p, 1, (n_points), 1, (nmodes)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "GLOMAP_CLIM_CALC_MD_MDT_ND";
  [[maybe_unused]] A1<double> aird(1, n_points);
  [[maybe_unused]] A2<double> nmr1d(1, n_points, 1, nmodes);
  [[maybe_unused]] A3<double> mmr1d(1, n_points, 1, nmodes, 1, ncp);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  glomap_clim_calc_aird(n_points, ptr(p_theta_levels_1d), ptr(t_theta_levels_1d), ptr(aird));
  get_gc_aerosol_fields_1d(n_points, ncp, i_glomap_clim_setup_in, ptr(gc_nd_nuc_sol_1d), ptr(gc_nuc_sol_su_1d), ptr(gc_nuc_sol_oc_1d), ptr(gc_nd_ait_sol_1d), ptr(gc_ait_sol_su_1d), ptr(gc_ait_sol_bc_1d), ptr(gc_ait_sol_oc_1d), ptr(gc_nd_acc_sol_1d), ptr(gc_acc_sol_su_1d), ptr(gc_acc_sol_bc_1d), ptr(gc_acc_sol_oc_1d), ptr(gc_acc_sol_ss_1d), ptr(gc_acc_sol_du_1d), ptr(gc_nd_cor_sol_1d), ptr(gc_cor_sol_su_1d), ptr(gc_cor_sol_bc_1d), ptr(gc_cor_sol_oc_1d), ptr(gc_cor_sol_ss_1d), ptr(gc_cor_sol_du_1d), ptr(gc_nd_ait_ins_1d), ptr(gc_ait_ins_bc_1d), ptr(gc_ait_ins_oc_1d), ptr(gc_nd_acc_ins_1d), ptr(gc_acc_ins_du_1d), ptr(gc_nd_cor_ins_1d), ptr(gc_cor_ins_du_1d), ptr(nmr1d), ptr(mmr1d));
  ukca_calc_md_mdt_nd(i_glomap_clim_setup_in, n_points, glomap_variables_climatology, ptr(aird), ptr(mmr1d), ptr(nmr1d), ptr(md), ptr(mdt), ptr(nd));
  return;
}

}  // namespace lfric::physics::uk
