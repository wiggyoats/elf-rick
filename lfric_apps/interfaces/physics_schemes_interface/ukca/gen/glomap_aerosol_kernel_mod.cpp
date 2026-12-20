// glomap_aerosol_kernel_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "interfaces/physics_schemes_interface/ukca/gen/glomap_aerosol_kernel_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/aerosol_config_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "ukca/modules/ukca_config_specification_mod.hpp"
#include "ukca/modules/ukca_mode_setup.hpp"
#include "ukca/gen/glomap_clim_interface_mod.hpp"

namespace lfric::physics::uk {

// glomap_aerosol_code (glomap_aerosol_kernel_mod.f90 lines 201-618)
void glomap_aerosol_code(int nlayers, lg rad_this_tstep, double* theta_in_wth_p, double* exner_in_wth_p, double* cf_bulk_p, double* cf_liquid_p, double* m_v_p, double* m_cf_p, double* n_nuc_sol_p, double* nuc_sol_su_p, double* nuc_sol_om_p, double* n_ait_sol_p, double* ait_sol_su_p, double* ait_sol_bc_p, double* ait_sol_om_p, double* n_acc_sol_p, double* acc_sol_su_p, double* acc_sol_bc_p, double* acc_sol_om_p, double* acc_sol_ss_p, double* n_cor_sol_p, double* cor_sol_su_p, double* cor_sol_bc_p, double* cor_sol_om_p, double* cor_sol_ss_p, double* n_ait_ins_p, double* ait_ins_bc_p, double* ait_ins_om_p, double* n_acc_ins_p, double* acc_ins_du_p, double* n_cor_ins_p, double* cor_ins_du_p, double* drydp_ait_sol_p, double* drydp_acc_sol_p, double* drydp_cor_sol_p, double* drydp_ait_ins_p, double* drydp_acc_ins_p, double* drydp_cor_ins_p, double* wetdp_ait_sol_p, double* wetdp_acc_sol_p, double* wetdp_cor_sol_p, double* rhopar_ait_sol_p, double* rhopar_acc_sol_p, double* rhopar_cor_sol_p, double* rhopar_ait_ins_p, double* rhopar_acc_ins_p, double* rhopar_cor_ins_p, double* pvol_wat_ait_sol_p, double* pvol_wat_acc_sol_p, double* pvol_wat_cor_sol_p, double* pvol_su_ait_sol_p, double* pvol_bc_ait_sol_p, double* pvol_om_ait_sol_p, double* pvol_su_acc_sol_p, double* pvol_bc_acc_sol_p, double* pvol_om_acc_sol_p, double* pvol_ss_acc_sol_p, double* pvol_su_cor_sol_p, double* pvol_bc_cor_sol_p, double* pvol_om_cor_sol_p, double* pvol_ss_cor_sol_p, double* pvol_bc_ait_ins_p, double* pvol_om_ait_ins_p, double* pvol_du_acc_ins_p, double* pvol_du_cor_ins_p, double* cloud_drop_no_conc_p, int ndf_wth, int undf_wth, int* map_wth_p) {
  using aerosol_config_mod::l_radaer;
  using aerosol_config_mod::glomap_mode;
  using aerosol_config_mod::glomap_mode_ukca;
  using cloud_inputs_mod::rhcrit;
  using planet_constants_mod::p_zero;
  using planet_constants_mod::kappa;
  using ukca_config_specification_mod::i_sussbcocdu_7mode;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::mode_ait_sol; using ukca_mode_setup::mode_acc_sol; using ukca_mode_setup::mode_cor_sol;
  using ukca_mode_setup::mode_ait_insol; using ukca_mode_setup::mode_acc_insol; using ukca_mode_setup::mode_cor_insol;
  using ukca_mode_setup::cp_su; using ukca_mode_setup::cp_bc; using ukca_mode_setup::cp_oc; using ukca_mode_setup::cp_cl; using ukca_mode_setup::cp_du;
  V1<double> theta_in_wth{theta_in_wth_p, 1};
  V1<double> exner_in_wth{exner_in_wth_p, 1};
  V1<double> cf_bulk{cf_bulk_p, 1};
  V1<double> cf_liquid{cf_liquid_p, 1};
  V1<double> m_v{m_v_p, 1};
  V1<double> m_cf{m_cf_p, 1};
  V1<double> n_nuc_sol{n_nuc_sol_p, 1};
  V1<double> nuc_sol_su{nuc_sol_su_p, 1};
  V1<double> nuc_sol_om{nuc_sol_om_p, 1};
  V1<double> n_ait_sol{n_ait_sol_p, 1};
  V1<double> ait_sol_su{ait_sol_su_p, 1};
  V1<double> ait_sol_bc{ait_sol_bc_p, 1};
  V1<double> ait_sol_om{ait_sol_om_p, 1};
  V1<double> n_acc_sol{n_acc_sol_p, 1};
  V1<double> acc_sol_su{acc_sol_su_p, 1};
  V1<double> acc_sol_bc{acc_sol_bc_p, 1};
  V1<double> acc_sol_om{acc_sol_om_p, 1};
  V1<double> acc_sol_ss{acc_sol_ss_p, 1};
  V1<double> n_cor_sol{n_cor_sol_p, 1};
  V1<double> cor_sol_su{cor_sol_su_p, 1};
  V1<double> cor_sol_bc{cor_sol_bc_p, 1};
  V1<double> cor_sol_om{cor_sol_om_p, 1};
  V1<double> cor_sol_ss{cor_sol_ss_p, 1};
  V1<double> n_ait_ins{n_ait_ins_p, 1};
  V1<double> ait_ins_bc{ait_ins_bc_p, 1};
  V1<double> ait_ins_om{ait_ins_om_p, 1};
  V1<double> n_acc_ins{n_acc_ins_p, 1};
  V1<double> acc_ins_du{acc_ins_du_p, 1};
  V1<double> n_cor_ins{n_cor_ins_p, 1};
  V1<double> cor_ins_du{cor_ins_du_p, 1};
  V1<double> drydp_ait_sol{drydp_ait_sol_p, 1};
  V1<double> drydp_acc_sol{drydp_acc_sol_p, 1};
  V1<double> drydp_cor_sol{drydp_cor_sol_p, 1};
  V1<double> drydp_ait_ins{drydp_ait_ins_p, 1};
  V1<double> drydp_acc_ins{drydp_acc_ins_p, 1};
  V1<double> drydp_cor_ins{drydp_cor_ins_p, 1};
  V1<double> wetdp_ait_sol{wetdp_ait_sol_p, 1};
  V1<double> wetdp_acc_sol{wetdp_acc_sol_p, 1};
  V1<double> wetdp_cor_sol{wetdp_cor_sol_p, 1};
  V1<double> rhopar_ait_sol{rhopar_ait_sol_p, 1};
  V1<double> rhopar_acc_sol{rhopar_acc_sol_p, 1};
  V1<double> rhopar_cor_sol{rhopar_cor_sol_p, 1};
  V1<double> rhopar_ait_ins{rhopar_ait_ins_p, 1};
  V1<double> rhopar_acc_ins{rhopar_acc_ins_p, 1};
  V1<double> rhopar_cor_ins{rhopar_cor_ins_p, 1};
  V1<double> pvol_wat_ait_sol{pvol_wat_ait_sol_p, 1};
  V1<double> pvol_wat_acc_sol{pvol_wat_acc_sol_p, 1};
  V1<double> pvol_wat_cor_sol{pvol_wat_cor_sol_p, 1};
  V1<double> pvol_su_ait_sol{pvol_su_ait_sol_p, 1};
  V1<double> pvol_bc_ait_sol{pvol_bc_ait_sol_p, 1};
  V1<double> pvol_om_ait_sol{pvol_om_ait_sol_p, 1};
  V1<double> pvol_su_acc_sol{pvol_su_acc_sol_p, 1};
  V1<double> pvol_bc_acc_sol{pvol_bc_acc_sol_p, 1};
  V1<double> pvol_om_acc_sol{pvol_om_acc_sol_p, 1};
  V1<double> pvol_ss_acc_sol{pvol_ss_acc_sol_p, 1};
  V1<double> pvol_su_cor_sol{pvol_su_cor_sol_p, 1};
  V1<double> pvol_bc_cor_sol{pvol_bc_cor_sol_p, 1};
  V1<double> pvol_om_cor_sol{pvol_om_cor_sol_p, 1};
  V1<double> pvol_ss_cor_sol{pvol_ss_cor_sol_p, 1};
  V1<double> pvol_bc_ait_ins{pvol_bc_ait_ins_p, 1};
  V1<double> pvol_om_ait_ins{pvol_om_ait_ins_p, 1};
  V1<double> pvol_du_acc_ins{pvol_du_acc_ins_p, 1};
  V1<double> pvol_du_cor_ins{pvol_du_cor_ins_p, 1};
  V1<double> cloud_drop_no_conc{cloud_drop_no_conc_p, 1};
  V1<int> map_wth{map_wth_p, 1};
  const int ncp_lfric = 6;
  const double act_radius = 37.5e-9;
  const double cmcubed_to_mcubed = 1.0e+6;
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] A1<double> p_theta_levels_1d(1, nlayers);
  [[maybe_unused]] A1<double> t_theta_levels_1d(1, nlayers);
  [[maybe_unused]] A1<double> q_um(1, nlayers);
  [[maybe_unused]] A1<double> qcf_um(1, nlayers);
  [[maybe_unused]] A1<double> cloud_liq_frac_um(1, nlayers);
  [[maybe_unused]] A1<double> cloud_blk_frac_um(1, nlayers);
  [[maybe_unused]] A1<double> rh_crit_um(1, nlayers);
  [[maybe_unused]] A1<double> n_nuc_sol_um(1, nlayers);
  [[maybe_unused]] A1<double> nuc_sol_su_um(1, nlayers);
  [[maybe_unused]] A1<double> nuc_sol_om_um(1, nlayers);
  [[maybe_unused]] A1<double> n_ait_sol_um(1, nlayers);
  [[maybe_unused]] A1<double> ait_sol_su_um(1, nlayers);
  [[maybe_unused]] A1<double> ait_sol_bc_um(1, nlayers);
  [[maybe_unused]] A1<double> ait_sol_om_um(1, nlayers);
  [[maybe_unused]] A1<double> n_acc_sol_um(1, nlayers);
  [[maybe_unused]] A1<double> acc_sol_su_um(1, nlayers);
  [[maybe_unused]] A1<double> acc_sol_bc_um(1, nlayers);
  [[maybe_unused]] A1<double> acc_sol_om_um(1, nlayers);
  [[maybe_unused]] A1<double> acc_sol_ss_um(1, nlayers);
  [[maybe_unused]] A1<double> acc_sol_du_um(1, nlayers);
  [[maybe_unused]] A1<double> n_cor_sol_um(1, nlayers);
  [[maybe_unused]] A1<double> cor_sol_su_um(1, nlayers);
  [[maybe_unused]] A1<double> cor_sol_bc_um(1, nlayers);
  [[maybe_unused]] A1<double> cor_sol_om_um(1, nlayers);
  [[maybe_unused]] A1<double> cor_sol_ss_um(1, nlayers);
  [[maybe_unused]] A1<double> cor_sol_du_um(1, nlayers);
  [[maybe_unused]] A1<double> n_ait_ins_um(1, nlayers);
  [[maybe_unused]] A1<double> ait_ins_bc_um(1, nlayers);
  [[maybe_unused]] A1<double> ait_ins_om_um(1, nlayers);
  [[maybe_unused]] A1<double> n_acc_ins_um(1, nlayers);
  [[maybe_unused]] A1<double> acc_ins_du_um(1, nlayers);
  [[maybe_unused]] A1<double> n_cor_ins_um(1, nlayers);
  [[maybe_unused]] A1<double> cor_ins_du_um(1, nlayers);
  [[maybe_unused]] A2<double> drydp(1, nlayers, 1, nmodes);
  [[maybe_unused]] A2<double> wetdp(1, nlayers, 1, nmodes);
  [[maybe_unused]] A2<double> rhopar(1, nlayers, 1, nmodes);
  [[maybe_unused]] A2<double> pvol_wat(1, nlayers, 1, nmodes);
  [[maybe_unused]] A3<double> pvol(1, nlayers, 1, nmodes, 1, ncp_lfric);
  [[maybe_unused]] A1<double> cdnc_1d(1, nlayers);
  { const int _e1 = nlayers;
  for (k = 1; k <= _e1; ++k) {
    p_theta_levels_1d(k) = (p_zero * frpow((exner_in_wth((map_wth(1) + k))), ((1.0 / kappa))));
  } }
  { const int _e2 = nlayers;
  for (k = 1; k <= _e2; ++k) {
    t_theta_levels_1d(k) = (exner_in_wth((map_wth(1) + k)) * theta_in_wth((map_wth(1) + k)));
  } }
  if ((glomap_mode == glomap_mode_ukca)) {
    throw std::runtime_error("glomap_aerosol_code: lines 456-460 not ported (not run in the BOMEX reference)");
  } else {
    { const int _e3 = nlayers;
    for (k = 1; k <= _e3; ++k) {
      n_nuc_sol_um(k) = 0.0;
      nuc_sol_su_um(k) = 0.0;
      nuc_sol_om_um(k) = 0.0;
    } }
  }
  { const int _e4 = nlayers;
  for (k = 1; k <= _e4; ++k) {
    n_ait_sol_um(k) = n_ait_sol((map_wth(1) + k));
    ait_sol_su_um(k) = ait_sol_su((map_wth(1) + k));
    ait_sol_bc_um(k) = ait_sol_bc((map_wth(1) + k));
    ait_sol_om_um(k) = ait_sol_om((map_wth(1) + k));
    n_acc_sol_um(k) = n_acc_sol((map_wth(1) + k));
    acc_sol_su_um(k) = acc_sol_su((map_wth(1) + k));
    acc_sol_bc_um(k) = acc_sol_bc((map_wth(1) + k));
    acc_sol_om_um(k) = acc_sol_om((map_wth(1) + k));
    acc_sol_ss_um(k) = acc_sol_ss((map_wth(1) + k));
    acc_sol_du_um(k) = 0.0;
    n_cor_sol_um(k) = n_cor_sol((map_wth(1) + k));
    cor_sol_su_um(k) = cor_sol_su((map_wth(1) + k));
    cor_sol_bc_um(k) = cor_sol_bc((map_wth(1) + k));
    cor_sol_om_um(k) = cor_sol_om((map_wth(1) + k));
    cor_sol_ss_um(k) = cor_sol_ss((map_wth(1) + k));
    cor_sol_du_um(k) = 0.0;
    n_ait_ins_um(k) = n_ait_ins((map_wth(1) + k));
    ait_ins_bc_um(k) = ait_ins_bc((map_wth(1) + k));
    ait_ins_om_um(k) = ait_ins_om((map_wth(1) + k));
    n_acc_ins_um(k) = n_acc_ins((map_wth(1) + k));
    acc_ins_du_um(k) = acc_ins_du((map_wth(1) + k));
    n_cor_ins_um(k) = n_cor_ins((map_wth(1) + k));
    cor_ins_du_um(k) = cor_ins_du((map_wth(1) + k));
  } }
  { const int _e5 = nlayers;
  for (k = 1; k <= _e5; ++k) {
    q_um(k) = m_v((map_wth(1) + k));
    qcf_um(k) = m_cf((map_wth(1) + k));
    cloud_blk_frac_um(k) = cf_bulk((map_wth(1) + k));
    cloud_liq_frac_um(k) = cf_liquid((map_wth(1) + k));
    rh_crit_um(k) = rhcrit[k];  // hand
  } }
  glomap_clim_interface(nlayers, i_sussbcocdu_7mode, rad_this_tstep, l_radaer, act_radius, ptr(p_theta_levels_1d), ptr(t_theta_levels_1d), ptr(n_nuc_sol_um), ptr(nuc_sol_su_um), ptr(nuc_sol_om_um), ptr(n_ait_sol_um), ptr(ait_sol_su_um), ptr(ait_sol_bc_um), ptr(ait_sol_om_um), ptr(n_acc_sol_um), ptr(acc_sol_su_um), ptr(acc_sol_bc_um), ptr(acc_sol_om_um), ptr(acc_sol_ss_um), ptr(acc_sol_du_um), ptr(n_cor_sol_um), ptr(cor_sol_su_um), ptr(cor_sol_bc_um), ptr(cor_sol_om_um), ptr(cor_sol_ss_um), ptr(cor_sol_du_um), ptr(n_ait_ins_um), ptr(ait_ins_bc_um), ptr(ait_ins_om_um), ptr(n_acc_ins_um), ptr(acc_ins_du_um), ptr(n_cor_ins_um), ptr(cor_ins_du_um), ptr(rh_crit_um), ptr(q_um), ptr(qcf_um), ptr(cloud_liq_frac_um), ptr(cloud_blk_frac_um), ptr(cdnc_1d), ptr(drydp), ptr(wetdp), ptr(rhopar), ptr(pvol_wat), ptr(pvol));
  cloud_drop_no_conc((map_wth(1) + 0)) = (cmcubed_to_mcubed * cdnc_1d(1));
  { const int _e6 = nlayers;
  for (k = 1; k <= _e6; ++k) {
    cloud_drop_no_conc((map_wth(1) + k)) = (cmcubed_to_mcubed * cdnc_1d(k));
  } }
  if ((rad_this_tstep && l_radaer)) {
    for (k = 1; k <= nlayers; ++k) {
    drydp_ait_sol((map_wth(1) + k)) = drydp(k, mode_ait_sol);
    drydp_acc_sol((map_wth(1) + k)) = drydp(k, mode_acc_sol);
    drydp_cor_sol((map_wth(1) + k)) = drydp(k, mode_cor_sol);
    drydp_ait_ins((map_wth(1) + k)) = drydp(k, mode_ait_insol);
    drydp_acc_ins((map_wth(1) + k)) = drydp(k, mode_acc_insol);
    drydp_cor_ins((map_wth(1) + k)) = drydp(k, mode_cor_insol);
    wetdp_ait_sol((map_wth(1) + k)) = wetdp(k, mode_ait_sol);
    wetdp_acc_sol((map_wth(1) + k)) = wetdp(k, mode_acc_sol);
    wetdp_cor_sol((map_wth(1) + k)) = wetdp(k, mode_cor_sol);
    rhopar_ait_sol((map_wth(1) + k)) = rhopar(k, mode_ait_sol);
    rhopar_acc_sol((map_wth(1) + k)) = rhopar(k, mode_acc_sol);
    rhopar_cor_sol((map_wth(1) + k)) = rhopar(k, mode_cor_sol);
    rhopar_ait_ins((map_wth(1) + k)) = rhopar(k, mode_ait_insol);
    rhopar_acc_ins((map_wth(1) + k)) = rhopar(k, mode_acc_insol);
    rhopar_cor_ins((map_wth(1) + k)) = rhopar(k, mode_cor_insol);
    pvol_wat_ait_sol((map_wth(1) + k)) = pvol_wat(k, mode_ait_sol);
    pvol_wat_acc_sol((map_wth(1) + k)) = pvol_wat(k, mode_acc_sol);
    pvol_wat_cor_sol((map_wth(1) + k)) = pvol_wat(k, mode_cor_sol);
    pvol_su_ait_sol((map_wth(1) + k)) = pvol(k, mode_ait_sol, cp_su);
    pvol_bc_ait_sol((map_wth(1) + k)) = pvol(k, mode_ait_sol, cp_bc);
    pvol_om_ait_sol((map_wth(1) + k)) = pvol(k, mode_ait_sol, cp_oc);
    pvol_su_acc_sol((map_wth(1) + k)) = pvol(k, mode_acc_sol, cp_su);
    pvol_bc_acc_sol((map_wth(1) + k)) = pvol(k, mode_acc_sol, cp_bc);
    pvol_om_acc_sol((map_wth(1) + k)) = pvol(k, mode_acc_sol, cp_oc);
    pvol_ss_acc_sol((map_wth(1) + k)) = pvol(k, mode_acc_sol, cp_cl);
    pvol_su_cor_sol((map_wth(1) + k)) = pvol(k, mode_cor_sol, cp_su);
    pvol_bc_cor_sol((map_wth(1) + k)) = pvol(k, mode_cor_sol, cp_bc);
    pvol_om_cor_sol((map_wth(1) + k)) = pvol(k, mode_cor_sol, cp_oc);
    pvol_ss_cor_sol((map_wth(1) + k)) = pvol(k, mode_cor_sol, cp_cl);
    pvol_bc_ait_ins((map_wth(1) + k)) = pvol(k, mode_ait_insol, cp_bc);
    pvol_om_ait_ins((map_wth(1) + k)) = pvol(k, mode_ait_insol, cp_oc);
    pvol_du_acc_ins((map_wth(1) + k)) = pvol(k, mode_acc_insol, cp_du);
    pvol_du_cor_ins((map_wth(1) + k)) = pvol(k, mode_cor_insol, cp_du);
    }
    drydp_ait_sol((map_wth(1) + 0)) = drydp(1, mode_ait_sol);
    drydp_acc_sol((map_wth(1) + 0)) = drydp(1, mode_acc_sol);
    drydp_cor_sol((map_wth(1) + 0)) = drydp(1, mode_cor_sol);
    drydp_ait_ins((map_wth(1) + 0)) = drydp(1, mode_ait_insol);
    drydp_acc_ins((map_wth(1) + 0)) = drydp(1, mode_acc_insol);
    drydp_cor_ins((map_wth(1) + 0)) = drydp(1, mode_cor_insol);
    wetdp_ait_sol((map_wth(1) + 0)) = wetdp(1, mode_ait_sol);
    wetdp_acc_sol((map_wth(1) + 0)) = wetdp(1, mode_acc_sol);
    wetdp_cor_sol((map_wth(1) + 0)) = wetdp(1, mode_cor_sol);
    rhopar_ait_sol((map_wth(1) + 0)) = rhopar(1, mode_ait_sol);
    rhopar_acc_sol((map_wth(1) + 0)) = rhopar(1, mode_acc_sol);
    rhopar_cor_sol((map_wth(1) + 0)) = rhopar(1, mode_cor_sol);
    rhopar_ait_ins((map_wth(1) + 0)) = rhopar(1, mode_ait_insol);
    rhopar_acc_ins((map_wth(1) + 0)) = rhopar(1, mode_acc_insol);
    rhopar_cor_ins((map_wth(1) + 0)) = rhopar(1, mode_cor_insol);
    pvol_wat_ait_sol((map_wth(1) + 0)) = pvol_wat(1, mode_ait_sol);
    pvol_wat_acc_sol((map_wth(1) + 0)) = pvol_wat(1, mode_acc_sol);
    pvol_wat_cor_sol((map_wth(1) + 0)) = pvol_wat(1, mode_cor_sol);
    pvol_su_ait_sol((map_wth(1) + 0)) = pvol(1, mode_ait_sol, cp_su);
    pvol_bc_ait_sol((map_wth(1) + 0)) = pvol(1, mode_ait_sol, cp_bc);
    pvol_om_ait_sol((map_wth(1) + 0)) = pvol(1, mode_ait_sol, cp_oc);
    pvol_su_acc_sol((map_wth(1) + 0)) = pvol(1, mode_acc_sol, cp_su);
    pvol_bc_acc_sol((map_wth(1) + 0)) = pvol(1, mode_acc_sol, cp_bc);
    pvol_om_acc_sol((map_wth(1) + 0)) = pvol(1, mode_acc_sol, cp_oc);
    pvol_ss_acc_sol((map_wth(1) + 0)) = pvol(1, mode_acc_sol, cp_cl);
    pvol_su_cor_sol((map_wth(1) + 0)) = pvol(1, mode_cor_sol, cp_su);
    pvol_bc_cor_sol((map_wth(1) + 0)) = pvol(1, mode_cor_sol, cp_bc);
    pvol_om_cor_sol((map_wth(1) + 0)) = pvol(1, mode_cor_sol, cp_oc);
    pvol_ss_cor_sol((map_wth(1) + 0)) = pvol(1, mode_cor_sol, cp_cl);
    pvol_bc_ait_ins((map_wth(1) + 0)) = pvol(1, mode_ait_insol, cp_bc);
    pvol_om_ait_ins((map_wth(1) + 0)) = pvol(1, mode_ait_insol, cp_oc);
    pvol_du_acc_ins((map_wth(1) + 0)) = pvol(1, mode_acc_insol, cp_du);
    pvol_du_cor_ins((map_wth(1) + 0)) = pvol(1, mode_cor_insol, cp_du);
  }
}

}  // namespace lfric::physics::uk
