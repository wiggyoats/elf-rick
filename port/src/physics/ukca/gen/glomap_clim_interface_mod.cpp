// glomap_clim_interface_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/glomap_clim_interface_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/gen/glomap_clim_calc_rh_frac_clear_mod.hpp"
#include "physics/ukca/gen/glomap_clim_calc_md_mdt_nd_mod.hpp"
#include "physics/ukca/gen/ukca_calc_drydiam.hpp"
#include "physics/ukca/gen/ukca_cdnc_jones_mod.hpp"
#include "physics/ukca/gen/ukca_volume_mode.hpp"

namespace lfric::physics::uk {

// glomap_clim_interface (glomap_clim_interface_mod.f90 lines 49-269)
void glomap_clim_interface(int n_points, int i_glomap_clim_setup, lg rad_this_tstep, lg l_radaer, double act_radius, double* p_theta_levels_1d_p, double* t_theta_levels_1d_p, double* gc_nd_nuc_sol_1d_p, double* gc_nuc_sol_su_1d_p, double* gc_nuc_sol_om_1d_p, double* gc_nd_ait_sol_1d_p, double* gc_ait_sol_su_1d_p, double* gc_ait_sol_bc_1d_p, double* gc_ait_sol_om_1d_p, double* gc_nd_acc_sol_1d_p, double* gc_acc_sol_su_1d_p, double* gc_acc_sol_bc_1d_p, double* gc_acc_sol_om_1d_p, double* gc_acc_sol_ss_1d_p, double* gc_acc_sol_du_1d_p, double* gc_nd_cor_sol_1d_p, double* gc_cor_sol_su_1d_p, double* gc_cor_sol_bc_1d_p, double* gc_cor_sol_om_1d_p, double* gc_cor_sol_ss_1d_p, double* gc_cor_sol_du_1d_p, double* gc_nd_ait_ins_1d_p, double* gc_ait_ins_bc_1d_p, double* gc_ait_ins_om_1d_p, double* gc_nd_acc_ins_1d_p, double* gc_acc_ins_du_1d_p, double* gc_nd_cor_ins_1d_p, double* gc_cor_ins_du_1d_p, double* rhcrit_1d_p, double* q_1d_p, double* qcf_1d_p, double* cloud_liq_frac_1d_p, double* cloud_blk_frac_1d_p, double* cdnc_1d_p, double* drydp_p, double* wetdp_p, double* rhopar_p, double* pvol_wat_p, double* pvol_p) {
  using ukca_config_specification_mod::glomap_variables_climatology;
  using ukca_mode_setup::nmodes;
  V1<double> p_theta_levels_1d{p_theta_levels_1d_p, 1};
  V1<double> t_theta_levels_1d{t_theta_levels_1d_p, 1};
  V1<double> gc_nd_nuc_sol_1d{gc_nd_nuc_sol_1d_p, 1};
  V1<double> gc_nuc_sol_su_1d{gc_nuc_sol_su_1d_p, 1};
  V1<double> gc_nuc_sol_om_1d{gc_nuc_sol_om_1d_p, 1};
  V1<double> gc_nd_ait_sol_1d{gc_nd_ait_sol_1d_p, 1};
  V1<double> gc_ait_sol_su_1d{gc_ait_sol_su_1d_p, 1};
  V1<double> gc_ait_sol_bc_1d{gc_ait_sol_bc_1d_p, 1};
  V1<double> gc_ait_sol_om_1d{gc_ait_sol_om_1d_p, 1};
  V1<double> gc_nd_acc_sol_1d{gc_nd_acc_sol_1d_p, 1};
  V1<double> gc_acc_sol_su_1d{gc_acc_sol_su_1d_p, 1};
  V1<double> gc_acc_sol_bc_1d{gc_acc_sol_bc_1d_p, 1};
  V1<double> gc_acc_sol_om_1d{gc_acc_sol_om_1d_p, 1};
  V1<double> gc_acc_sol_ss_1d{gc_acc_sol_ss_1d_p, 1};
  V1<double> gc_acc_sol_du_1d{gc_acc_sol_du_1d_p, 1};
  V1<double> gc_nd_cor_sol_1d{gc_nd_cor_sol_1d_p, 1};
  V1<double> gc_cor_sol_su_1d{gc_cor_sol_su_1d_p, 1};
  V1<double> gc_cor_sol_bc_1d{gc_cor_sol_bc_1d_p, 1};
  V1<double> gc_cor_sol_om_1d{gc_cor_sol_om_1d_p, 1};
  V1<double> gc_cor_sol_ss_1d{gc_cor_sol_ss_1d_p, 1};
  V1<double> gc_cor_sol_du_1d{gc_cor_sol_du_1d_p, 1};
  V1<double> gc_nd_ait_ins_1d{gc_nd_ait_ins_1d_p, 1};
  V1<double> gc_ait_ins_bc_1d{gc_ait_ins_bc_1d_p, 1};
  V1<double> gc_ait_ins_om_1d{gc_ait_ins_om_1d_p, 1};
  V1<double> gc_nd_acc_ins_1d{gc_nd_acc_ins_1d_p, 1};
  V1<double> gc_acc_ins_du_1d{gc_acc_ins_du_1d_p, 1};
  V1<double> gc_nd_cor_ins_1d{gc_nd_cor_ins_1d_p, 1};
  V1<double> gc_cor_ins_du_1d{gc_cor_ins_du_1d_p, 1};
  V1<double> rhcrit_1d{rhcrit_1d_p, 1};
  V1<double> q_1d{q_1d_p, 1};
  V1<double> qcf_1d{qcf_1d_p, 1};
  V1<double> cloud_liq_frac_1d{cloud_liq_frac_1d_p, 1};
  V1<double> cloud_blk_frac_1d{cloud_blk_frac_1d_p, 1};
  V1<double> cdnc_1d{cdnc_1d_p, 1};
  V2<double> drydp{drydp_p, 1, (n_points), 1, (nmodes)};
  V2<double> wetdp{wetdp_p, 1, (n_points), 1, (nmodes)};
  V2<double> rhopar{rhopar_p, 1, (n_points), 1, (nmodes)};
  V2<double> pvol_wat{pvol_wat_p, 1, (n_points), 1, (nmodes)};
  V3<double> pvol{pvol_p, 1, (n_points), 1, (nmodes), 1, (glomap_variables_climatology.ncp)};
  const std::string routinename = "GLOMAP_CLIM_INTERFACE";
  const int zhook_in = 0;
  const int zhook_out = 1;
  [[maybe_unused]] A2<double> nd(1, n_points, 1, nmodes);
  [[maybe_unused]] A2<double> mdt(1, n_points, 1, nmodes);
  [[maybe_unused]] A3<double> md(1, n_points, 1, nmodes, 1, glomap_variables_climatology.ncp);
  [[maybe_unused]] A2<double> dvol(1, n_points, 1, nmodes);
  [[maybe_unused]] A1<double> rh_clr_1d(1, n_points);
  [[maybe_unused]] A2<double> wvol(1, n_points, 1, nmodes);
  [[maybe_unused]] A2<double> mdwat(1, n_points, 1, nmodes);
  [[maybe_unused]] A1<double> ccn_1d(1, n_points);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  for (int _i1 = 1; _i1 <= n_points; ++_i1)
    cdnc_1d(_i1) = 0.0;
  for (int _i3 = 1; _i3 <= nmodes; ++_i3)
    for (int _i2 = 1; _i2 <= n_points; ++_i2)
      drydp(_i2, _i3) = 0.0;
  for (int _i5 = 1; _i5 <= nmodes; ++_i5)
    for (int _i4 = 1; _i4 <= n_points; ++_i4)
      wetdp(_i4, _i5) = 0.0;
  for (int _i7 = 1; _i7 <= nmodes; ++_i7)
    for (int _i6 = 1; _i6 <= n_points; ++_i6)
      pvol_wat(_i6, _i7) = 0.0;
  for (int _i9 = 1; _i9 <= nmodes; ++_i9)
    for (int _i8 = 1; _i8 <= n_points; ++_i8)
      nd(_i8, _i9) = 0.0;
  for (int _i11 = 1; _i11 <= nmodes; ++_i11)
    for (int _i10 = 1; _i10 <= n_points; ++_i10)
      mdt(_i10, _i11) = 0.0;
  for (int _i14 = 1; _i14 <= glomap_variables_climatology.ncp; ++_i14)
    for (int _i13 = 1; _i13 <= nmodes; ++_i13)
      for (int _i12 = 1; _i12 <= n_points; ++_i12)
        md(_i12, _i13, _i14) = 0.0;
  for (int _i16 = 1; _i16 <= nmodes; ++_i16)
    for (int _i15 = 1; _i15 <= n_points; ++_i15)
      dvol(_i15, _i16) = 0.0;
  for (int _i17 = 1; _i17 <= n_points; ++_i17)
    rh_clr_1d(_i17) = 0.0;
  for (int _i19 = 1; _i19 <= nmodes; ++_i19)
    for (int _i18 = 1; _i18 <= n_points; ++_i18)
      wvol(_i18, _i19) = 0.0;
  for (int _i21 = 1; _i21 <= nmodes; ++_i21)
    for (int _i20 = 1; _i20 <= n_points; ++_i20)
      mdwat(_i20, _i21) = 0.0;
  for (int _i22 = 1; _i22 <= n_points; ++_i22)
    ccn_1d(_i22) = 0.0;
  for (int _i25 = 1; _i25 <= glomap_variables_climatology.ncp; ++_i25)
    for (int _i24 = 1; _i24 <= nmodes; ++_i24)
      for (int _i23 = 1; _i23 <= n_points; ++_i23)
        pvol(_i23, _i24, _i25) = 0.0;
  glomap_clim_calc_rh_frac_clear(n_points, ptr(q_1d), ptr(qcf_1d), ptr(cloud_liq_frac_1d), ptr(cloud_blk_frac_1d), ptr(t_theta_levels_1d), ptr(p_theta_levels_1d), ptr(rhcrit_1d), ptr(rh_clr_1d));
  glomap_clim_calc_md_mdt_nd(n_points, glomap_variables_climatology.ncp, i_glomap_clim_setup, ptr(p_theta_levels_1d), ptr(t_theta_levels_1d), ptr(gc_nd_nuc_sol_1d), ptr(gc_nuc_sol_su_1d), ptr(gc_nuc_sol_om_1d), ptr(gc_nd_ait_sol_1d), ptr(gc_ait_sol_su_1d), ptr(gc_ait_sol_bc_1d), ptr(gc_ait_sol_om_1d), ptr(gc_nd_acc_sol_1d), ptr(gc_acc_sol_su_1d), ptr(gc_acc_sol_bc_1d), ptr(gc_acc_sol_om_1d), ptr(gc_acc_sol_ss_1d), ptr(gc_acc_sol_du_1d), ptr(gc_nd_cor_sol_1d), ptr(gc_cor_sol_su_1d), ptr(gc_cor_sol_bc_1d), ptr(gc_cor_sol_om_1d), ptr(gc_cor_sol_ss_1d), ptr(gc_cor_sol_du_1d), ptr(gc_nd_ait_ins_1d), ptr(gc_ait_ins_bc_1d), ptr(gc_ait_ins_om_1d), ptr(gc_nd_acc_ins_1d), ptr(gc_acc_ins_du_1d), ptr(gc_nd_cor_ins_1d), ptr(gc_cor_ins_du_1d), ptr(nd), ptr(md), ptr(mdt));
  ukca_calc_drydiam(n_points, glomap_variables_climatology, ptr(nd), ptr(md), ptr(mdt), ptr(drydp), ptr(dvol));
  if ((rad_this_tstep && l_radaer)) {
    ukca_volume_mode(glomap_variables_climatology, n_points, ptr(nd), ptr(md), ptr(mdt), ptr(rh_clr_1d), ptr(dvol), ptr(drydp), ptr(t_theta_levels_1d), ptr(p_theta_levels_1d), ptr(q_1d), ptr(mdwat), ptr(wvol), ptr(wetdp), ptr(rhopar), ptr(pvol), ptr(pvol_wat));
  }
  ukca_cdnc_jones(n_points, act_radius, ptr(drydp), ptr(nd), glomap_variables_climatology, ptr(ccn_1d), ptr(cdnc_1d));
  return;
}

}  // namespace lfric::physics::uk
