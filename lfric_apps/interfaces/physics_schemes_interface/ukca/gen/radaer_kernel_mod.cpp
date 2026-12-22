// radaer_kernel_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "interfaces/physics_schemes_interface/ukca/gen/radaer_kernel_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/aerosol_config_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/socrates_init_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/um_physics_init_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"  // hand
#include "ukca/modules/ukca_mode_setup.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/planet_config_mod.hpp"
#include "ukca/modules/ukca_radaer_precalc.hpp"
#include "science/physics_schemes/um/modules/ukca_option_mod.hpp"
#include "ukca/modules/ukca_radaer_lfric_list_mod.hpp"
#include "ukca/modules/ukca_radaer_lfric_init_mod.hpp"
#include "ukca/gen/ukca_radaer_lfric_api_mod.hpp"

namespace lfric::physics::uk {

// radaer_code (radaer_kernel_mod.f90 lines 278-1687)
void radaer_code(int nlayers, double* theta_in_wth_p, double* exner_in_wth_p, double* exner_in_w3_p, double* rho_in_wth_p, double* dz_in_wth_p, int* trop_level_p, double* lit_fraction_p, double* n_ait_sol_p, double* ait_sol_su_p, double* ait_sol_bc_p, double* ait_sol_om_p, double* n_acc_sol_p, double* acc_sol_su_p, double* acc_sol_bc_p, double* acc_sol_om_p, double* acc_sol_ss_p, double* n_cor_sol_p, double* cor_sol_su_p, double* cor_sol_bc_p, double* cor_sol_om_p, double* cor_sol_ss_p, double* n_ait_ins_p, double* ait_ins_bc_p, double* ait_ins_om_p, double* n_acc_ins_p, double* acc_ins_du_p, double* n_cor_ins_p, double* cor_ins_du_p, double* drydp_ait_sol_p, double* drydp_acc_sol_p, double* drydp_cor_sol_p, double* drydp_ait_ins_p, double* drydp_acc_ins_p, double* drydp_cor_ins_p, double* wetdp_ait_sol_p, double* wetdp_acc_sol_p, double* wetdp_cor_sol_p, double* rhopar_ait_sol_p, double* rhopar_acc_sol_p, double* rhopar_cor_sol_p, double* rhopar_ait_ins_p, double* rhopar_acc_ins_p, double* rhopar_cor_ins_p, double* pvol_wat_ait_sol_p, double* pvol_wat_acc_sol_p, double* pvol_wat_cor_sol_p, double* pvol_su_ait_sol_p, double* pvol_bc_ait_sol_p, double* pvol_om_ait_sol_p, double* pvol_su_acc_sol_p, double* pvol_bc_acc_sol_p, double* pvol_om_acc_sol_p, double* pvol_ss_acc_sol_p, double* pvol_su_cor_sol_p, double* pvol_bc_cor_sol_p, double* pvol_om_cor_sol_p, double* pvol_ss_cor_sol_p, double* pvol_bc_ait_ins_p, double* pvol_om_ait_ins_p, double* pvol_du_acc_ins_p, double* pvol_du_cor_ins_p, double* aer_mix_ratio_p, double* aer_sw_absorption_p, double* aer_sw_scattering_p, double* aer_sw_asymmetry_p, double* aer_lw_absorption_p, double* aer_lw_scattering_p, double* aer_lw_asymmetry_p, V1<double>& aod_ukca_ait_sol, V1<double>& aaod_ukca_ait_sol, V1<double>& aod_ukca_acc_sol, V1<double>& aaod_ukca_acc_sol, V1<double>& aod_ukca_cor_sol, V1<double>& aaod_ukca_cor_sol, V1<double>& aod_ukca_ait_ins, V1<double>& aaod_ukca_ait_ins, V1<double>& aod_ukca_acc_ins, V1<double>& aaod_ukca_acc_ins, V1<double>& aod_ukca_cor_ins, V1<double>& aaod_ukca_cor_ins, int ndf_wth, int undf_wth, int* map_wth_p, int ndf_w3, int undf_w3, int* map_w3_p, int ndf_2d, int undf_2d, int* map_2d_p, int ndf_mode, int undf_mode, int* map_mode_p, int ndf_rmode_sw, int undf_rmode_sw, int* map_rmode_sw_p, int ndf_rmode_lw, int undf_rmode_lw, int* map_rmode_lw_p, int ndf_aod_wavel, int undf_aod_wavel, int* map_aod_wavel_p) {
  using aerosol_config_mod::n_radaer_step;
  using aerosol_config_mod::l_ukca_radaer_sustrat;
  using socrates_init_mod::n_sw_band;
  using socrates_init_mod::sw_n_band_exclude;
  using socrates_init_mod::sw_index_exclude;
  using socrates_init_mod::n_lw_band;
  using socrates_init_mod::lw_n_band_exclude;
  using socrates_init_mod::lw_index_exclude;
  using um_physics_init_mod::n_radaer_mode;
  using um_physics_init_mod::n_aer_mode_sw;
  using um_physics_init_mod::n_aer_mode_lw;
  using nlsizes_namelist_mod::row_length;
  using nlsizes_namelist_mod::rows;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::ncp_max;
  using planet_config_mod::p_zero;
  using planet_config_mod::kappa;
  using ukca_radaer_precalc::npd_ukca_aod_wavel;
  using ukca_option_mod::do_not_prescribe;
  using ukca_radaer_lfric_list_mod::pvol_comp_names;
  using ukca_radaer_lfric_list_mod::comp_names;
  using ukca_radaer_lfric_list_mod::mode_names;
  using ukca_radaer_lfric_list_mod::rhopar_mode_names;
  using ukca_radaer_lfric_list_mod::dry_diam_mode_names;
  using ukca_radaer_lfric_list_mod::modal_volume_names;
  using ukca_radaer_lfric_list_mod::ait_sol_volume_names;
  using ukca_radaer_lfric_list_mod::acc_sol_volume_names;
  using ukca_radaer_lfric_list_mod::cor_sol_volume_names;
  using ukca_radaer_lfric_list_mod::ait_ins_volume_names;
  using ukca_radaer_lfric_list_mod::acc_ins_volume_names;
  using ukca_radaer_lfric_list_mod::cor_ins_volume_names;
  using ukca_radaer_lfric_list_mod::modal_wtv_names;
  using ukca_radaer_lfric_list_mod::wet_diam_mode_names;
  using ukca_radaer_lfric_init_mod::n_ukca_mode;
  using ukca_radaer_lfric_init_mod::n_ukca_cpnt;
  V1<double> theta_in_wth{theta_in_wth_p, 1};
  V1<double> exner_in_wth{exner_in_wth_p, 1};
  V1<double> exner_in_w3{exner_in_w3_p, 1};
  V1<double> rho_in_wth{rho_in_wth_p, 1};
  V1<double> dz_in_wth{dz_in_wth_p, 1};
  V1<int> trop_level{trop_level_p, 1};
  V1<double> lit_fraction{lit_fraction_p, 1};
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
  V1<double> aer_mix_ratio{aer_mix_ratio_p, 1};
  V1<double> aer_sw_absorption{aer_sw_absorption_p, 1};
  V1<double> aer_sw_scattering{aer_sw_scattering_p, 1};
  V1<double> aer_sw_asymmetry{aer_sw_asymmetry_p, 1};
  V1<double> aer_lw_absorption{aer_lw_absorption_p, 1};
  V1<double> aer_lw_scattering{aer_lw_scattering_p, 1};
  V1<double> aer_lw_asymmetry{aer_lw_asymmetry_p, 1};
  V1<int> map_wth{map_wth_p, 1};
  V1<int> map_w3{map_w3_p, 1};
  V1<int> map_2d{map_2d_p, 1};
  V1<int> map_mode{map_mode_p, 1};
  V1<int> map_rmode_sw{map_rmode_sw_p, 1};
  V1<int> map_rmode_lw{map_rmode_lw_p, 1};
  V1<int> map_aod_wavel{map_aod_wavel_p, 1};
  const lg l_exclude_sw = true;
  const lg l_exclude_lw = true;
  const int i_ukca_radaer_prescribe_ssa = do_not_prescribe;
  const int nd_prof_ssa = 1;
  const int nd_layr_ssa = 1;
  const int nd_band_ssa = 1;
  const lg l_inverted = false;
  const double one_minus_eps = (1.0 - std::numeric_limits<double>::epsilon());
  const double minus1_plus_eps = ((-1.0) + std::numeric_limits<double>::epsilon());
  [[maybe_unused]] int npd_exclude_lw = uninit_value<int>();
  [[maybe_unused]] int npd_exclude_sw = uninit_value<int>();
  [[maybe_unused]] A3<double> ukca_radaer_presc_ssa(1, nd_prof_ssa, 1, nd_layr_ssa, 1, nd_band_ssa);
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int i_band = uninit_value<int>();
  [[maybe_unused]] int i_mode = uninit_value<int>();
  [[maybe_unused]] int i_rmode = uninit_value<int>();
  [[maybe_unused]] int mm = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  [[maybe_unused]] int n_fields = uninit_value<int>();
  [[maybe_unused]] int nn_fields = uninit_value<int>();
  [[maybe_unused]] int ncp_max_x_nmodes = uninit_value<int>();
  [[maybe_unused]] A3<double> p_theta_levels(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> t_theta_levels(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> d_mass_theta_levels(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> ukca_comp_vol;
  [[maybe_unused]] A3<double> ukca_mix_ratio;
  [[maybe_unused]] A3<double> ukca_dry_diam;
  [[maybe_unused]] A3<double> ukca_wet_diam;
  [[maybe_unused]] A3<double> ukca_modal_nbr;
  [[maybe_unused]] A3<double> ukca_modal_rho;
  [[maybe_unused]] A3<double> ukca_modal_vol;
  [[maybe_unused]] A3<double> ukca_modal_wtv;
  [[maybe_unused]] A3<double> ukca_mode_mix_ratio;
  [[maybe_unused]] A4<double> aer_lw_absorption_radaer;
  [[maybe_unused]] A4<double> aer_lw_scattering_radaer;
  [[maybe_unused]] A4<double> aer_lw_asymmetry_radaer;
  [[maybe_unused]] A4<double> aer_sw_absorption_radaer;
  [[maybe_unused]] A4<double> aer_sw_scattering_radaer;
  [[maybe_unused]] A4<double> aer_sw_asymmetry_radaer;
  [[maybe_unused]] A3<double> aod_ukca_all_modes;
  [[maybe_unused]] A3<double> sod_ukca_all_modes;
  [[maybe_unused]] A3<double> aaod_ukca_all_modes;
  [[maybe_unused]] A1<int> trindxrad(1, (row_length * rows));
  [[maybe_unused]] A2<double> aod_ukca_this_mode(1, (row_length * rows), 1, npd_ukca_aod_wavel);
  [[maybe_unused]] A2<double> sod_ukca_this_mode(1, (row_length * rows), 1, npd_ukca_aod_wavel);
  [[maybe_unused]] A2<double> aaod_ukca_this_mode(1, (row_length * rows), 1, npd_ukca_aod_wavel);
  [[maybe_unused]] lg l_aod_ukca_ait_sol = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_aaod_ukca_ait_sol = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_aod_ukca_acc_sol = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_aaod_ukca_acc_sol = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_aod_ukca_cor_sol = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_aaod_ukca_cor_sol = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_aod_ukca_ait_ins = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_aaod_ukca_ait_ins = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_aod_ukca_acc_ins = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_aaod_ukca_acc_ins = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_aod_ukca_cor_ins = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_aaod_ukca_cor_ins = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_any_lit_points = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  ncp_max_x_nmodes = (ncp_max * nmodes);
  npd_exclude_lw = lw_index_exclude.size(1);
  npd_exclude_sw = sw_index_exclude.size(1);
  trindxrad(1) = trop_level(map_2d(1));
  l_aod_ukca_ait_sol = ((!(aod_ukca_ait_sol.p == nullptr)));
  l_aaod_ukca_ait_sol = ((!(aaod_ukca_ait_sol.p == nullptr)));
  l_aod_ukca_acc_sol = ((!(aod_ukca_acc_sol.p == nullptr)));
  l_aaod_ukca_acc_sol = ((!(aaod_ukca_acc_sol.p == nullptr)));
  l_aod_ukca_cor_sol = ((!(aod_ukca_cor_sol.p == nullptr)));
  l_aaod_ukca_cor_sol = ((!(aaod_ukca_cor_sol.p == nullptr)));
  l_aod_ukca_ait_ins = ((!(aod_ukca_ait_ins.p == nullptr)));
  l_aaod_ukca_ait_ins = ((!(aaod_ukca_ait_ins.p == nullptr)));
  l_aod_ukca_acc_ins = ((!(aod_ukca_acc_ins.p == nullptr)));
  l_aaod_ukca_acc_ins = ((!(aaod_ukca_acc_ins.p == nullptr)));
  l_aod_ukca_cor_ins = ((!(aod_ukca_cor_ins.p == nullptr)));
  l_aaod_ukca_cor_ins = ((!(aaod_ukca_cor_ins.p == nullptr)));
  ukca_mode_mix_ratio = A3<double>(1, 1, 1, nlayers, 1, n_radaer_mode);
  aer_lw_absorption_radaer = A4<double>(1, 1, 1, nlayers, 1, n_radaer_mode, 1, n_lw_band);
  aer_lw_scattering_radaer = A4<double>(1, 1, 1, nlayers, 1, n_radaer_mode, 1, n_lw_band);
  aer_lw_asymmetry_radaer = A4<double>(1, 1, 1, nlayers, 1, n_radaer_mode, 1, n_lw_band);
  aer_sw_absorption_radaer = A4<double>(1, 1, 1, nlayers, 1, n_radaer_mode, 1, n_sw_band);
  aer_sw_scattering_radaer = A4<double>(1, 1, 1, nlayers, 1, n_radaer_mode, 1, n_sw_band);
  aer_sw_asymmetry_radaer = A4<double>(1, 1, 1, nlayers, 1, n_radaer_mode, 1, n_sw_band);
  aod_ukca_all_modes = A3<double>(1, 1, 1, npd_ukca_aod_wavel, 1, n_ukca_mode);
  sod_ukca_all_modes = A3<double>(1, 1, 1, npd_ukca_aod_wavel, 1, n_ukca_mode);
  aaod_ukca_all_modes = A3<double>(1, 1, 1, npd_ukca_aod_wavel, 1, n_ukca_mode);
  l_any_lit_points = false;
  if ((n_radaer_step > 1)) {
    l_any_lit_points = true;
  } else {
    if ((lit_fraction(map_2d(1)) > 0.0)) {
      l_any_lit_points = true;
    }
  }
  trindxrad(1) = trop_level(map_2d(1));
  { const int _e1 = nlayers;
  for (k = 1; k <= _e1; ++k) {
    p_theta_levels(1, 1, k) = (p_zero * frpow((exner_in_wth((map_wth(1) + k))), ((1.0 / kappa))));
  } }
  { const int _e2 = nlayers;
  for (k = 1; k <= _e2; ++k) {
    t_theta_levels(1, 1, k) = (exner_in_wth((map_wth(1) + k)) * theta_in_wth((map_wth(1) + k)));
  } }
  n_fields = pvol_comp_names.size();
  ukca_comp_vol = A3<double>(1, n_fields, 1, 1, 1, nlayers);
  for (int _i5 = ukca_comp_vol.lb(3); _i5 <= ukca_comp_vol.ub(3); ++_i5)
    for (int _i4 = ukca_comp_vol.lb(2); _i4 <= ukca_comp_vol.ub(2); ++_i4)
      for (int _i3 = ukca_comp_vol.lb(1); _i3 <= ukca_comp_vol.ub(1); ++_i3)
        ukca_comp_vol(_i3, _i4, _i5) = 0.0;
  { const int _e6 = n_fields;
  for (m = 1; m <= _e6; ++m) {
    { const auto _c7 = ftrim(std::string(pvol_comp_names(m)));
    if (fstreq(std::string(_c7), std::string("fldname_pvol_su_ait_sol"))) {
      { const int _e8 = nlayers;
      for (k = 1; k <= _e8; ++k) {
        ukca_comp_vol(m, 1, k) = static_cast<double>(pvol_su_ait_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c7), std::string("fldname_pvol_bc_ait_sol"))) {
      { const int _e9 = nlayers;
      for (k = 1; k <= _e9; ++k) {
        ukca_comp_vol(m, 1, k) = static_cast<double>(pvol_bc_ait_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c7), std::string("fldname_pvol_om_ait_sol"))) {
      { const int _e10 = nlayers;
      for (k = 1; k <= _e10; ++k) {
        ukca_comp_vol(m, 1, k) = static_cast<double>(pvol_om_ait_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c7), std::string("fldname_pvol_su_acc_sol"))) {
      { const int _e11 = nlayers;
      for (k = 1; k <= _e11; ++k) {
        ukca_comp_vol(m, 1, k) = static_cast<double>(pvol_su_acc_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c7), std::string("fldname_pvol_bc_acc_sol"))) {
      { const int _e12 = nlayers;
      for (k = 1; k <= _e12; ++k) {
        ukca_comp_vol(m, 1, k) = static_cast<double>(pvol_bc_acc_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c7), std::string("fldname_pvol_om_acc_sol"))) {
      { const int _e13 = nlayers;
      for (k = 1; k <= _e13; ++k) {
        ukca_comp_vol(m, 1, k) = static_cast<double>(pvol_om_acc_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c7), std::string("fldname_pvol_ss_acc_sol"))) {
      { const int _e14 = nlayers;
      for (k = 1; k <= _e14; ++k) {
        ukca_comp_vol(m, 1, k) = static_cast<double>(pvol_ss_acc_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c7), std::string("fldname_pvol_du_acc_sol"))) {
      { const int _e15 = nlayers;
      for (k = 1; k <= _e15; ++k) {
        ukca_comp_vol(m, 1, k) = 0.0;
      } }
    }
    else if (fstreq(std::string(_c7), std::string("fldname_pvol_su_cor_sol"))) {
      { const int _e16 = nlayers;
      for (k = 1; k <= _e16; ++k) {
        ukca_comp_vol(m, 1, k) = static_cast<double>(pvol_su_cor_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c7), std::string("fldname_pvol_bc_cor_sol"))) {
      { const int _e17 = nlayers;
      for (k = 1; k <= _e17; ++k) {
        ukca_comp_vol(m, 1, k) = static_cast<double>(pvol_bc_cor_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c7), std::string("fldname_pvol_om_cor_sol"))) {
      { const int _e18 = nlayers;
      for (k = 1; k <= _e18; ++k) {
        ukca_comp_vol(m, 1, k) = static_cast<double>(pvol_om_cor_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c7), std::string("fldname_pvol_ss_cor_sol"))) {
      { const int _e19 = nlayers;
      for (k = 1; k <= _e19; ++k) {
        ukca_comp_vol(m, 1, k) = static_cast<double>(pvol_ss_cor_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c7), std::string("fldname_pvol_du_cor_sol"))) {
      { const int _e20 = nlayers;
      for (k = 1; k <= _e20; ++k) {
        ukca_comp_vol(m, 1, k) = 0.0;
      } }
    }
    else if (fstreq(std::string(_c7), std::string("fldname_pvol_bc_ait_ins"))) {
      { const int _e21 = nlayers;
      for (k = 1; k <= _e21; ++k) {
        ukca_comp_vol(m, 1, k) = static_cast<double>(pvol_bc_ait_ins((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c7), std::string("fldname_pvol_om_ait_ins"))) {
      { const int _e22 = nlayers;
      for (k = 1; k <= _e22; ++k) {
        ukca_comp_vol(m, 1, k) = static_cast<double>(pvol_om_ait_ins((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c7), std::string("fldname_pvol_du_acc_ins"))) {
      { const int _e23 = nlayers;
      for (k = 1; k <= _e23; ++k) {
        ukca_comp_vol(m, 1, k) = static_cast<double>(pvol_du_acc_ins((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c7), std::string("fldname_pvol_du_cor_ins"))) {
      { const int _e24 = nlayers;
      for (k = 1; k <= _e24; ++k) {
        ukca_comp_vol(m, 1, k) = static_cast<double>(pvol_du_cor_ins((map_wth(1) + k)));
      } }
    }
    else {
    }
    }
  } }
  n_fields = comp_names.size();
  ukca_mix_ratio = A3<double>(1, n_fields, 1, 1, 1, nlayers);
  for (int _i27 = ukca_mix_ratio.lb(3); _i27 <= ukca_mix_ratio.ub(3); ++_i27)
    for (int _i26 = ukca_mix_ratio.lb(2); _i26 <= ukca_mix_ratio.ub(2); ++_i26)
      for (int _i25 = ukca_mix_ratio.lb(1); _i25 <= ukca_mix_ratio.ub(1); ++_i25)
        ukca_mix_ratio(_i25, _i26, _i27) = 0.0;
  { const int _e28 = n_fields;
  for (m = 1; m <= _e28; ++m) {
    { const auto _c29 = ftrim(std::string(comp_names(m)));
    if (fstreq(std::string(_c29), std::string("fldname_ait_sol_su"))) {
      { const int _e30 = nlayers;
      for (k = 1; k <= _e30; ++k) {
        ukca_mix_ratio(m, 1, k) = static_cast<double>(ait_sol_su((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c29), std::string("fldname_ait_sol_bc"))) {
      { const int _e31 = nlayers;
      for (k = 1; k <= _e31; ++k) {
        ukca_mix_ratio(m, 1, k) = static_cast<double>(ait_sol_bc((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c29), std::string("fldname_ait_sol_om"))) {
      { const int _e32 = nlayers;
      for (k = 1; k <= _e32; ++k) {
        ukca_mix_ratio(m, 1, k) = static_cast<double>(ait_sol_om((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c29), std::string("fldname_acc_sol_su"))) {
      { const int _e33 = nlayers;
      for (k = 1; k <= _e33; ++k) {
        ukca_mix_ratio(m, 1, k) = static_cast<double>(acc_sol_su((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c29), std::string("fldname_acc_sol_bc"))) {
      { const int _e34 = nlayers;
      for (k = 1; k <= _e34; ++k) {
        ukca_mix_ratio(m, 1, k) = static_cast<double>(acc_sol_bc((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c29), std::string("fldname_acc_sol_om"))) {
      { const int _e35 = nlayers;
      for (k = 1; k <= _e35; ++k) {
        ukca_mix_ratio(m, 1, k) = static_cast<double>(acc_sol_om((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c29), std::string("fldname_acc_sol_ss"))) {
      { const int _e36 = nlayers;
      for (k = 1; k <= _e36; ++k) {
        ukca_mix_ratio(m, 1, k) = static_cast<double>(acc_sol_ss((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c29), std::string("fldname_acc_sol_du"))) {
      { const int _e37 = nlayers;
      for (k = 1; k <= _e37; ++k) {
        ukca_mix_ratio(m, 1, k) = 0.0;
      } }
    }
    else if (fstreq(std::string(_c29), std::string("fldname_cor_sol_su"))) {
      { const int _e38 = nlayers;
      for (k = 1; k <= _e38; ++k) {
        ukca_mix_ratio(m, 1, k) = static_cast<double>(cor_sol_su((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c29), std::string("fldname_cor_sol_bc"))) {
      { const int _e39 = nlayers;
      for (k = 1; k <= _e39; ++k) {
        ukca_mix_ratio(m, 1, k) = static_cast<double>(cor_sol_bc((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c29), std::string("fldname_cor_sol_om"))) {
      { const int _e40 = nlayers;
      for (k = 1; k <= _e40; ++k) {
        ukca_mix_ratio(m, 1, k) = static_cast<double>(cor_sol_om((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c29), std::string("fldname_cor_sol_ss"))) {
      { const int _e41 = nlayers;
      for (k = 1; k <= _e41; ++k) {
        ukca_mix_ratio(m, 1, k) = static_cast<double>(cor_sol_ss((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c29), std::string("fldname_cor_sol_du"))) {
      { const int _e42 = nlayers;
      for (k = 1; k <= _e42; ++k) {
        ukca_mix_ratio(m, 1, k) = 0.0;
      } }
    }
    else if (fstreq(std::string(_c29), std::string("fldname_ait_ins_bc"))) {
      { const int _e43 = nlayers;
      for (k = 1; k <= _e43; ++k) {
        ukca_mix_ratio(m, 1, k) = static_cast<double>(ait_ins_bc((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c29), std::string("fldname_ait_ins_om"))) {
      { const int _e44 = nlayers;
      for (k = 1; k <= _e44; ++k) {
        ukca_mix_ratio(m, 1, k) = static_cast<double>(ait_ins_om((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c29), std::string("fldname_acc_ins_du"))) {
      { const int _e45 = nlayers;
      for (k = 1; k <= _e45; ++k) {
        ukca_mix_ratio(m, 1, k) = static_cast<double>(acc_ins_du((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c29), std::string("fldname_cor_ins_du"))) {
      { const int _e46 = nlayers;
      for (k = 1; k <= _e46; ++k) {
        ukca_mix_ratio(m, 1, k) = static_cast<double>(cor_ins_du((map_wth(1) + k)));
      } }
    }
    else {
    }
    }
  } }
  n_fields = mode_names.size();
  ukca_modal_nbr = A3<double>(1, 1, 1, nlayers, 1, n_fields);
  for (int _i49 = ukca_modal_nbr.lb(3); _i49 <= ukca_modal_nbr.ub(3); ++_i49)
    for (int _i48 = ukca_modal_nbr.lb(2); _i48 <= ukca_modal_nbr.ub(2); ++_i48)
      for (int _i47 = ukca_modal_nbr.lb(1); _i47 <= ukca_modal_nbr.ub(1); ++_i47)
        ukca_modal_nbr(_i47, _i48, _i49) = 0.0;
  { const int _e50 = n_fields;
  for (m = 1; m <= _e50; ++m) {
    { const auto _c51 = ftrim(std::string(mode_names(m)));
    if (fstreq(std::string(_c51), std::string("fldname_n_nuc_sol"))) {
      throw std::runtime_error("radaer_code: lines 878-880 not ported (not run in the BOMEX reference)");
    }
    else if (fstreq(std::string(_c51), std::string("fldname_n_ait_sol"))) {
      { const int _e52 = nlayers;
      for (k = 1; k <= _e52; ++k) {
        ukca_modal_nbr(1, k, m) = static_cast<double>(n_ait_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c51), std::string("fldname_n_acc_sol"))) {
      { const int _e53 = nlayers;
      for (k = 1; k <= _e53; ++k) {
        ukca_modal_nbr(1, k, m) = static_cast<double>(n_acc_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c51), std::string("fldname_n_cor_sol"))) {
      { const int _e54 = nlayers;
      for (k = 1; k <= _e54; ++k) {
        ukca_modal_nbr(1, k, m) = static_cast<double>(n_cor_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c51), std::string("fldname_n_ait_ins"))) {
      { const int _e55 = nlayers;
      for (k = 1; k <= _e55; ++k) {
        ukca_modal_nbr(1, k, m) = static_cast<double>(n_ait_ins((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c51), std::string("fldname_n_acc_ins"))) {
      { const int _e56 = nlayers;
      for (k = 1; k <= _e56; ++k) {
        ukca_modal_nbr(1, k, m) = static_cast<double>(n_acc_ins((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c51), std::string("fldname_n_cor_ins"))) {
      { const int _e57 = nlayers;
      for (k = 1; k <= _e57; ++k) {
        ukca_modal_nbr(1, k, m) = static_cast<double>(n_cor_ins((map_wth(1) + k)));
      } }
    }
    else {
    }
    }
  } }
  n_fields = rhopar_mode_names.size();
  ukca_modal_rho = A3<double>(1, 1, 1, nlayers, 1, n_fields);
  for (int _i60 = ukca_modal_rho.lb(3); _i60 <= ukca_modal_rho.ub(3); ++_i60)
    for (int _i59 = ukca_modal_rho.lb(2); _i59 <= ukca_modal_rho.ub(2); ++_i59)
      for (int _i58 = ukca_modal_rho.lb(1); _i58 <= ukca_modal_rho.ub(1); ++_i58)
        ukca_modal_rho(_i58, _i59, _i60) = 0.0;
  { const int _e61 = n_fields;
  for (m = 1; m <= _e61; ++m) {
    { const auto _c62 = ftrim(std::string(rhopar_mode_names(m)));
    if (fstreq(std::string(_c62), std::string("fldname_rhopar_ait_sol"))) {
      { const int _e63 = nlayers;
      for (k = 1; k <= _e63; ++k) {
        ukca_modal_rho(1, k, m) = static_cast<double>(rhopar_ait_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c62), std::string("fldname_rhopar_acc_sol"))) {
      { const int _e64 = nlayers;
      for (k = 1; k <= _e64; ++k) {
        ukca_modal_rho(1, k, m) = static_cast<double>(rhopar_acc_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c62), std::string("fldname_rhopar_cor_sol"))) {
      { const int _e65 = nlayers;
      for (k = 1; k <= _e65; ++k) {
        ukca_modal_rho(1, k, m) = static_cast<double>(rhopar_cor_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c62), std::string("fldname_rhopar_ait_ins"))) {
      { const int _e66 = nlayers;
      for (k = 1; k <= _e66; ++k) {
        ukca_modal_rho(1, k, m) = static_cast<double>(rhopar_ait_ins((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c62), std::string("fldname_rhopar_acc_ins"))) {
      { const int _e67 = nlayers;
      for (k = 1; k <= _e67; ++k) {
        ukca_modal_rho(1, k, m) = static_cast<double>(rhopar_acc_ins((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c62), std::string("fldname_rhopar_cor_ins"))) {
      { const int _e68 = nlayers;
      for (k = 1; k <= _e68; ++k) {
        ukca_modal_rho(1, k, m) = static_cast<double>(rhopar_cor_ins((map_wth(1) + k)));
      } }
    }
    else {
    }
    }
  } }
  n_fields = dry_diam_mode_names.size();
  ukca_dry_diam = A3<double>(1, 1, 1, nlayers, 1, n_fields);
  for (int _i71 = ukca_dry_diam.lb(3); _i71 <= ukca_dry_diam.ub(3); ++_i71)
    for (int _i70 = ukca_dry_diam.lb(2); _i70 <= ukca_dry_diam.ub(2); ++_i70)
      for (int _i69 = ukca_dry_diam.lb(1); _i69 <= ukca_dry_diam.ub(1); ++_i69)
        ukca_dry_diam(_i69, _i70, _i71) = 0.0;
  { const int _e72 = n_fields;
  for (m = 1; m <= _e72; ++m) {
    { const auto _c73 = ftrim(std::string(dry_diam_mode_names(m)));
    if (fstreq(std::string(_c73), std::string("fldname_drydp_ait_sol"))) {
      { const int _e74 = nlayers;
      for (k = 1; k <= _e74; ++k) {
        ukca_dry_diam(1, k, m) = static_cast<double>(drydp_ait_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c73), std::string("fldname_drydp_acc_sol"))) {
      { const int _e75 = nlayers;
      for (k = 1; k <= _e75; ++k) {
        ukca_dry_diam(1, k, m) = static_cast<double>(drydp_acc_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c73), std::string("fldname_drydp_cor_sol"))) {
      { const int _e76 = nlayers;
      for (k = 1; k <= _e76; ++k) {
        ukca_dry_diam(1, k, m) = static_cast<double>(drydp_cor_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c73), std::string("fldname_drydp_ait_ins"))) {
      { const int _e77 = nlayers;
      for (k = 1; k <= _e77; ++k) {
        ukca_dry_diam(1, k, m) = static_cast<double>(drydp_ait_ins((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c73), std::string("fldname_drydp_acc_ins"))) {
      { const int _e78 = nlayers;
      for (k = 1; k <= _e78; ++k) {
        ukca_dry_diam(1, k, m) = static_cast<double>(drydp_acc_ins((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c73), std::string("fldname_drydp_cor_ins"))) {
      { const int _e79 = nlayers;
      for (k = 1; k <= _e79; ++k) {
        ukca_dry_diam(1, k, m) = static_cast<double>(drydp_cor_ins((map_wth(1) + k)));
      } }
    }
    else {
    }
    }
  } }
  n_fields = modal_volume_names.size();
  ukca_modal_vol = A3<double>(1, 1, 1, nlayers, 1, n_fields);
  for (int _i82 = ukca_modal_vol.lb(3); _i82 <= ukca_modal_vol.ub(3); ++_i82)
    for (int _i81 = ukca_modal_vol.lb(2); _i81 <= ukca_modal_vol.ub(2); ++_i81)
      for (int _i80 = ukca_modal_vol.lb(1); _i80 <= ukca_modal_vol.ub(1); ++_i80)
        ukca_modal_vol(_i80, _i81, _i82) = 0.0;
  { const int _e83 = n_fields;
  for (m = 1; m <= _e83; ++m) {
    { const auto _c84 = ftrim(std::string(modal_volume_names(m)));
    if (fstreq(std::string(_c84), std::string("fldname_mod_vol_ait_sol"))) {
      nn_fields = ait_sol_volume_names.size();
      { const int _e85 = nn_fields;
      for (mm = 1; mm <= _e85; ++mm) {
        { const auto _c86 = ftrim(std::string(ait_sol_volume_names(mm)));
        if (fstreq(std::string(_c86), std::string("pvol_wat_ait_sol"))) {
          { const int _e87 = nlayers;
          for (k = 1; k <= _e87; ++k) {
            ukca_modal_vol(1, k, m) = (ukca_modal_vol(1, k, m) + static_cast<double>(pvol_wat_ait_sol((map_wth(1) + k))));
          } }
        }
        else if (fstreq(std::string(_c86), std::string("pvol_su_ait_sol"))) {
          { const int _e88 = nlayers;
          for (k = 1; k <= _e88; ++k) {
            ukca_modal_vol(1, k, m) = (ukca_modal_vol(1, k, m) + static_cast<double>(pvol_su_ait_sol((map_wth(1) + k))));
          } }
        }
        else if (fstreq(std::string(_c86), std::string("pvol_bc_ait_sol"))) {
          { const int _e89 = nlayers;
          for (k = 1; k <= _e89; ++k) {
            ukca_modal_vol(1, k, m) = (ukca_modal_vol(1, k, m) + static_cast<double>(pvol_bc_ait_sol((map_wth(1) + k))));
          } }
        }
        else if (fstreq(std::string(_c86), std::string("pvol_om_ait_sol"))) {
          { const int _e90 = nlayers;
          for (k = 1; k <= _e90; ++k) {
            ukca_modal_vol(1, k, m) = (ukca_modal_vol(1, k, m) + static_cast<double>(pvol_om_ait_sol((map_wth(1) + k))));
          } }
        }
        else if (fstreq(std::string(_c86), std::string("null"))) {
          throw std::runtime_error("radaer_code: lines 1030-1033 not ported (not run in the BOMEX reference)");
        }
        else {
        }
        }
      } }
    }
    else if (fstreq(std::string(_c84), std::string("fldname_mod_vol_acc_sol"))) {
      nn_fields = acc_sol_volume_names.size();
      { const int _e91 = nn_fields;
      for (mm = 1; mm <= _e91; ++mm) {
        { const auto _c92 = ftrim(std::string(acc_sol_volume_names(mm)));
        if (fstreq(std::string(_c92), std::string("pvol_wat_acc_sol"))) {
          { const int _e93 = nlayers;
          for (k = 1; k <= _e93; ++k) {
            ukca_modal_vol(1, k, m) = (ukca_modal_vol(1, k, m) + static_cast<double>(pvol_wat_acc_sol((map_wth(1) + k))));
          } }
        }
        else if (fstreq(std::string(_c92), std::string("pvol_su_acc_sol"))) {
          { const int _e94 = nlayers;
          for (k = 1; k <= _e94; ++k) {
            ukca_modal_vol(1, k, m) = (ukca_modal_vol(1, k, m) + static_cast<double>(pvol_su_acc_sol((map_wth(1) + k))));
          } }
        }
        else if (fstreq(std::string(_c92), std::string("pvol_bc_acc_sol"))) {
          { const int _e95 = nlayers;
          for (k = 1; k <= _e95; ++k) {
            ukca_modal_vol(1, k, m) = (ukca_modal_vol(1, k, m) + static_cast<double>(pvol_bc_acc_sol((map_wth(1) + k))));
          } }
        }
        else if (fstreq(std::string(_c92), std::string("pvol_om_acc_sol"))) {
          { const int _e96 = nlayers;
          for (k = 1; k <= _e96; ++k) {
            ukca_modal_vol(1, k, m) = (ukca_modal_vol(1, k, m) + static_cast<double>(pvol_om_acc_sol((map_wth(1) + k))));
          } }
        }
        else if (fstreq(std::string(_c92), std::string("pvol_ss_acc_sol"))) {
          { const int _e97 = nlayers;
          for (k = 1; k <= _e97; ++k) {
            ukca_modal_vol(1, k, m) = (ukca_modal_vol(1, k, m) + static_cast<double>(pvol_ss_acc_sol((map_wth(1) + k))));
          } }
        }
        else if (fstreq(std::string(_c92), std::string("null"))) {
          throw std::runtime_error("radaer_code: lines 1080-1083 not ported (not run in the BOMEX reference)");
        }
        else {
        }
        }
      } }
    }
    else if (fstreq(std::string(_c84), std::string("fldname_mod_vol_cor_sol"))) {
      nn_fields = cor_sol_volume_names.size();
      { const int _e98 = nn_fields;
      for (mm = 1; mm <= _e98; ++mm) {
        { const auto _c99 = ftrim(std::string(cor_sol_volume_names(mm)));
        if (fstreq(std::string(_c99), std::string("pvol_wat_cor_sol"))) {
          { const int _e100 = nlayers;
          for (k = 1; k <= _e100; ++k) {
            ukca_modal_vol(1, k, m) = (ukca_modal_vol(1, k, m) + static_cast<double>(pvol_wat_cor_sol((map_wth(1) + k))));
          } }
        }
        else if (fstreq(std::string(_c99), std::string("pvol_su_cor_sol"))) {
          { const int _e101 = nlayers;
          for (k = 1; k <= _e101; ++k) {
            ukca_modal_vol(1, k, m) = (ukca_modal_vol(1, k, m) + static_cast<double>(pvol_su_cor_sol((map_wth(1) + k))));
          } }
        }
        else if (fstreq(std::string(_c99), std::string("pvol_bc_cor_sol"))) {
          { const int _e102 = nlayers;
          for (k = 1; k <= _e102; ++k) {
            ukca_modal_vol(1, k, m) = (ukca_modal_vol(1, k, m) + static_cast<double>(pvol_bc_cor_sol((map_wth(1) + k))));
          } }
        }
        else if (fstreq(std::string(_c99), std::string("pvol_om_cor_sol"))) {
          { const int _e103 = nlayers;
          for (k = 1; k <= _e103; ++k) {
            ukca_modal_vol(1, k, m) = (ukca_modal_vol(1, k, m) + static_cast<double>(pvol_om_cor_sol((map_wth(1) + k))));
          } }
        }
        else if (fstreq(std::string(_c99), std::string("pvol_ss_cor_sol"))) {
          { const int _e104 = nlayers;
          for (k = 1; k <= _e104; ++k) {
            ukca_modal_vol(1, k, m) = (ukca_modal_vol(1, k, m) + static_cast<double>(pvol_ss_cor_sol((map_wth(1) + k))));
          } }
        }
        else if (fstreq(std::string(_c99), std::string("null"))) {
          throw std::runtime_error("radaer_code: lines 1130-1133 not ported (not run in the BOMEX reference)");
        }
        else {
        }
        }
      } }
    }
    else if (fstreq(std::string(_c84), std::string("fldname_mod_vol_ait_ins"))) {
      nn_fields = ait_ins_volume_names.size();
      { const int _e105 = nn_fields;
      for (mm = 1; mm <= _e105; ++mm) {
        { const auto _c106 = ftrim(std::string(ait_ins_volume_names(mm)));
        if (fstreq(std::string(_c106), std::string("pvol_bc_ait_ins"))) {
          { const int _e107 = nlayers;
          for (k = 1; k <= _e107; ++k) {
            ukca_modal_vol(1, k, m) = (ukca_modal_vol(1, k, m) + static_cast<double>(pvol_bc_ait_ins((map_wth(1) + k))));
          } }
        }
        else if (fstreq(std::string(_c106), std::string("pvol_om_ait_ins"))) {
          { const int _e108 = nlayers;
          for (k = 1; k <= _e108; ++k) {
            ukca_modal_vol(1, k, m) = (ukca_modal_vol(1, k, m) + static_cast<double>(pvol_om_ait_ins((map_wth(1) + k))));
          } }
        }
        else if (fstreq(std::string(_c106), std::string("null"))) {
          throw std::runtime_error("radaer_code: lines 1164-1167 not ported (not run in the BOMEX reference)");
        }
        else {
        }
        }
      } }
    }
    else if (fstreq(std::string(_c84), std::string("fldname_mod_vol_acc_ins"))) {
      nn_fields = acc_ins_volume_names.size();
      { const int _e109 = nn_fields;
      for (mm = 1; mm <= _e109; ++mm) {
        { const auto _c110 = ftrim(std::string(acc_ins_volume_names(mm)));
        if (fstreq(std::string(_c110), std::string("pvol_du_acc_ins"))) {
          { const int _e111 = nlayers;
          for (k = 1; k <= _e111; ++k) {
            ukca_modal_vol(1, k, m) = (ukca_modal_vol(1, k, m) + static_cast<double>(pvol_du_acc_ins((map_wth(1) + k))));
          } }
        }
        else if (fstreq(std::string(_c110), std::string("null"))) {
          throw std::runtime_error("radaer_code: lines 1192-1195 not ported (not run in the BOMEX reference)");
        }
        else {
        }
        }
      } }
    }
    else if (fstreq(std::string(_c84), std::string("fldname_mod_vol_cor_ins"))) {
      nn_fields = cor_ins_volume_names.size();
      { const int _e112 = nn_fields;
      for (mm = 1; mm <= _e112; ++mm) {
        { const auto _c113 = ftrim(std::string(cor_ins_volume_names(mm)));
        if (fstreq(std::string(_c113), std::string("pvol_du_cor_ins"))) {
          { const int _e114 = nlayers;
          for (k = 1; k <= _e114; ++k) {
            ukca_modal_vol(1, k, m) = (ukca_modal_vol(1, k, m) + static_cast<double>(pvol_du_cor_ins((map_wth(1) + k))));
          } }
        }
        else if (fstreq(std::string(_c113), std::string("null"))) {
          throw std::runtime_error("radaer_code: lines 1220-1223 not ported (not run in the BOMEX reference)");
        }
        else {
        }
        }
      } }
    }
    else {
    }
    }
  } }
  n_fields = modal_wtv_names.size();
  ukca_modal_wtv = A3<double>(1, 1, 1, nlayers, 1, n_fields);
  for (int _i117 = ukca_modal_wtv.lb(3); _i117 <= ukca_modal_wtv.ub(3); ++_i117)
    for (int _i116 = ukca_modal_wtv.lb(2); _i116 <= ukca_modal_wtv.ub(2); ++_i116)
      for (int _i115 = ukca_modal_wtv.lb(1); _i115 <= ukca_modal_wtv.ub(1); ++_i115)
        ukca_modal_wtv(_i115, _i116, _i117) = 0.0;
  { const int _e118 = n_fields;
  for (m = 1; m <= _e118; ++m) {
    { const auto _c119 = ftrim(std::string(modal_wtv_names(m)));
    if (fstreq(std::string(_c119), std::string("fldname_pvol_wat_ait_sol"))) {
      { const int _e120 = nlayers;
      for (k = 1; k <= _e120; ++k) {
        ukca_modal_wtv(1, k, m) = static_cast<double>(pvol_wat_ait_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c119), std::string("fldname_pvol_wat_acc_sol"))) {
      { const int _e121 = nlayers;
      for (k = 1; k <= _e121; ++k) {
        ukca_modal_wtv(1, k, m) = static_cast<double>(pvol_wat_acc_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c119), std::string("fldname_pvol_wat_cor_sol"))) {
      { const int _e122 = nlayers;
      for (k = 1; k <= _e122; ++k) {
        ukca_modal_wtv(1, k, m) = static_cast<double>(pvol_wat_cor_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c119), std::string("fldname_pvol_wat_ait_ins"))) {
      { const int _e123 = nlayers;
      for (k = 1; k <= _e123; ++k) {
        ukca_modal_wtv(1, k, m) = 0.0;
      } }
    }
    else if (fstreq(std::string(_c119), std::string("fldname_pvol_wat_acc_ins"))) {
      { const int _e124 = nlayers;
      for (k = 1; k <= _e124; ++k) {
        ukca_modal_wtv(1, k, m) = 0.0;
      } }
    }
    else if (fstreq(std::string(_c119), std::string("fldname_pvol_wat_cor_ins"))) {
      { const int _e125 = nlayers;
      for (k = 1; k <= _e125; ++k) {
        ukca_modal_wtv(1, k, m) = 0.0;
      } }
    }
    else {
    }
    }
  } }
  n_fields = wet_diam_mode_names.size();
  ukca_wet_diam = A3<double>(1, 1, 1, nlayers, 1, n_fields);
  for (int _i128 = ukca_wet_diam.lb(3); _i128 <= ukca_wet_diam.ub(3); ++_i128)
    for (int _i127 = ukca_wet_diam.lb(2); _i127 <= ukca_wet_diam.ub(2); ++_i127)
      for (int _i126 = ukca_wet_diam.lb(1); _i126 <= ukca_wet_diam.ub(1); ++_i126)
        ukca_wet_diam(_i126, _i127, _i128) = 0.0;
  { const int _e129 = n_fields;
  for (m = 1; m <= _e129; ++m) {
    { const auto _c130 = ftrim(std::string(wet_diam_mode_names(m)));
    if (fstreq(std::string(_c130), std::string("fldname_wetdp_ait_sol"))) {
      { const int _e131 = nlayers;
      for (k = 1; k <= _e131; ++k) {
        ukca_wet_diam(1, k, m) = static_cast<double>(wetdp_ait_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c130), std::string("fldname_wetdp_acc_sol"))) {
      { const int _e132 = nlayers;
      for (k = 1; k <= _e132; ++k) {
        ukca_wet_diam(1, k, m) = static_cast<double>(wetdp_acc_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c130), std::string("fldname_wetdp_cor_sol"))) {
      { const int _e133 = nlayers;
      for (k = 1; k <= _e133; ++k) {
        ukca_wet_diam(1, k, m) = static_cast<double>(wetdp_cor_sol((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c130), std::string("fldname_wetdp_ait_ins"))) {
      { const int _e134 = nlayers;
      for (k = 1; k <= _e134; ++k) {
        ukca_wet_diam(1, k, m) = static_cast<double>(drydp_ait_ins((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c130), std::string("fldname_wetdp_acc_ins"))) {
      { const int _e135 = nlayers;
      for (k = 1; k <= _e135; ++k) {
        ukca_wet_diam(1, k, m) = static_cast<double>(drydp_acc_ins((map_wth(1) + k)));
      } }
    }
    else if (fstreq(std::string(_c130), std::string("fldname_wetdp_cor_ins"))) {
      { const int _e136 = nlayers;
      for (k = 1; k <= _e136; ++k) {
        ukca_wet_diam(1, k, m) = static_cast<double>(drydp_cor_ins((map_wth(1) + k)));
      } }
    }
    else {
    }
    }
  } }
  if ((((((((((((((!(aod_ukca_ait_sol.p == nullptr))) || ((!(aaod_ukca_ait_sol.p == nullptr)))) || ((!(aod_ukca_acc_sol.p == nullptr)))) || ((!(aaod_ukca_acc_sol.p == nullptr)))) || ((!(aod_ukca_cor_sol.p == nullptr)))) || ((!(aaod_ukca_cor_sol.p == nullptr)))) || ((!(aod_ukca_ait_ins.p == nullptr)))) || ((!(aaod_ukca_ait_ins.p == nullptr)))) || ((!(aod_ukca_acc_ins.p == nullptr)))) || ((!(aaod_ukca_acc_ins.p == nullptr)))) || ((!(aod_ukca_cor_ins.p == nullptr)))) || ((!(aaod_ukca_cor_ins.p == nullptr))))) {
    // hand: lines 1336-1347, the mass thickness of the levels
    d_mass_theta_levels(1, 1, 1) = (rho_in_wth(map_wth(2)) * ((dz_in_wth(map_wth(2)) + dz_in_wth(map_wth(1)))));
    for (k = 2; k <= (nlayers - 1); ++k) d_mass_theta_levels(1, 1, k) = (rho_in_wth((map_wth(1) + k)) * dz_in_wth((map_wth(1) + k)));
    d_mass_theta_levels(1, 1, nlayers) = ((p_zero * frpow(exner_in_w3(((map_w3(1) + nlayers) - 1)), ((1.0 / kappa)))) / planet_constants_mod::g);
  }
  ukca_radaer_lfric_interface(((row_length * rows)), nlayers, npd_exclude_lw, npd_exclude_sw, npd_ukca_aod_wavel, ncp_max_x_nmodes, n_radaer_mode, n_sw_band, n_lw_band, ptr(sw_n_band_exclude), ptr(lw_n_band_exclude), ptr(sw_index_exclude), ptr(lw_index_exclude), n_ukca_mode, n_ukca_cpnt, nd_prof_ssa, nd_layr_ssa, nd_band_ssa, l_exclude_lw, l_exclude_sw, ptr(ukca_dry_diam), ptr(ukca_wet_diam), ptr(ukca_comp_vol), ptr(ukca_modal_vol), ptr(ukca_modal_rho), ptr(ukca_modal_wtv), l_inverted, l_ukca_radaer_sustrat, i_ukca_radaer_prescribe_ssa, ptr(trindxrad), l_any_lit_points, ptr(ukca_radaer_presc_ssa), ptr(ukca_mix_ratio), ptr(ukca_modal_nbr), ptr(p_theta_levels), ptr(t_theta_levels), l_aod_ukca_ait_sol, l_aaod_ukca_ait_sol, l_aod_ukca_acc_sol, l_aaod_ukca_acc_sol, l_aod_ukca_cor_sol, l_aaod_ukca_cor_sol, l_aod_ukca_ait_ins, l_aaod_ukca_ait_ins, l_aod_ukca_acc_ins, l_aaod_ukca_acc_ins, l_aod_ukca_cor_ins, l_aaod_ukca_cor_ins, ptr(d_mass_theta_levels), ptr(ukca_mode_mix_ratio), ptr(aer_lw_absorption_radaer), ptr(aer_sw_absorption_radaer), ptr(aer_lw_scattering_radaer), ptr(aer_sw_scattering_radaer), ptr(aer_lw_asymmetry_radaer), ptr(aer_sw_asymmetry_radaer), ptr(aod_ukca_all_modes), ptr(aaod_ukca_all_modes));
  { const int _e137 = n_radaer_mode;
  for (i_mode = 1; i_mode <= _e137; ++i_mode) {
    { const int _e138 = nlayers;
    for (k = 1; k <= _e138; ++k) {
      aer_mix_ratio(((map_mode(1) + ((((i_mode - 1)) * ((nlayers + 1))))) + k)) = ukca_mode_mix_ratio(1, k, i_mode);
    } }
  } }
  i_rmode = 0;
  { const int _e139 = n_lw_band;
  for (i_band = 1; i_band <= _e139; ++i_band) {
    { const int _e140 = n_radaer_mode;
    for (i_mode = 1; i_mode <= _e140; ++i_mode) {
      i_rmode = (i_rmode + 1);
      { const int _e141 = nlayers;
      for (k = 1; k <= _e141; ++k) {
        aer_lw_absorption(((map_rmode_lw(1) + ((((i_rmode - 1)) * ((nlayers + 1))))) + k)) = aer_lw_absorption_radaer(1, k, i_mode, i_band);
        aer_lw_scattering(((map_rmode_lw(1) + ((((i_rmode - 1)) * ((nlayers + 1))))) + k)) = aer_lw_scattering_radaer(1, k, i_mode, i_band);
        aer_lw_asymmetry(((map_rmode_lw(1) + ((((i_rmode - 1)) * ((nlayers + 1))))) + k)) = fmax2(minus1_plus_eps, fmin2(one_minus_eps, aer_lw_asymmetry_radaer(1, k, i_mode, i_band)));
      } }
    } }
    if ((n_aer_mode_lw > n_radaer_mode)) {
      i_rmode = ((i_rmode + n_aer_mode_lw) - n_radaer_mode);
    }
  } }
  i_rmode = 0;
  { const int _e142 = n_sw_band;
  for (i_band = 1; i_band <= _e142; ++i_band) {
    { const int _e143 = n_radaer_mode;
    for (i_mode = 1; i_mode <= _e143; ++i_mode) {
      i_rmode = (i_rmode + 1);
      { const int _e144 = nlayers;
      for (k = 1; k <= _e144; ++k) {
        if ((((lit_fraction(map_2d(1)) > 0.0)) || (n_radaer_step > 1))) {
          aer_sw_absorption(((map_rmode_sw(1) + ((((i_rmode - 1)) * ((nlayers + 1))))) + k)) = aer_sw_absorption_radaer(1, k, i_mode, i_band);
          aer_sw_scattering(((map_rmode_sw(1) + ((((i_rmode - 1)) * ((nlayers + 1))))) + k)) = aer_sw_scattering_radaer(1, k, i_mode, i_band);
          aer_sw_asymmetry(((map_rmode_sw(1) + ((((i_rmode - 1)) * ((nlayers + 1))))) + k)) = fmax2(minus1_plus_eps, fmin2(one_minus_eps, aer_sw_asymmetry_radaer(1, k, i_mode, i_band)));
        } else {
          aer_sw_absorption(((map_rmode_sw(1) + ((((i_rmode - 1)) * ((nlayers + 1))))) + k)) = 1.0;
          aer_sw_scattering(((map_rmode_sw(1) + ((((i_rmode - 1)) * ((nlayers + 1))))) + k)) = 1.0;
          aer_sw_asymmetry(((map_rmode_sw(1) + ((((i_rmode - 1)) * ((nlayers + 1))))) + k)) = one_minus_eps;
        }
      } }
    } }
    if ((n_aer_mode_sw > n_radaer_mode)) {
      i_rmode = ((i_rmode + n_aer_mode_sw) - n_radaer_mode);
    }
  } }
  if ((!(aod_ukca_ait_sol.p == nullptr))) {
    for (k = 1; k <= npd_ukca_aod_wavel; ++k) aod_ukca_ait_sol(((map_aod_wavel(1) + k) - 1)) = aod_ukca_all_modes(1, k, (ukca_mode_setup::mode_ait_sol - 1));  // hand: lines 1533-1538
  }
  if ((!(aaod_ukca_ait_sol.p == nullptr))) {
    for (k = 1; k <= npd_ukca_aod_wavel; ++k) aaod_ukca_ait_sol(((map_aod_wavel(1) + k) - 1)) = aaod_ukca_all_modes(1, k, (ukca_mode_setup::mode_ait_sol - 1));  // hand: lines 1542-1547
  }
  if ((!(aod_ukca_acc_sol.p == nullptr))) {
    for (k = 1; k <= npd_ukca_aod_wavel; ++k) aod_ukca_acc_sol(((map_aod_wavel(1) + k) - 1)) = aod_ukca_all_modes(1, k, (ukca_mode_setup::mode_acc_sol - 1));  // hand: lines 1555-1560
  }
  if ((!(aaod_ukca_acc_sol.p == nullptr))) {
    for (k = 1; k <= npd_ukca_aod_wavel; ++k) aaod_ukca_acc_sol(((map_aod_wavel(1) + k) - 1)) = aaod_ukca_all_modes(1, k, (ukca_mode_setup::mode_acc_sol - 1));  // hand: lines 1564-1569
  }
  if ((!(aod_ukca_cor_sol.p == nullptr))) {
    for (k = 1; k <= npd_ukca_aod_wavel; ++k) aod_ukca_cor_sol(((map_aod_wavel(1) + k) - 1)) = aod_ukca_all_modes(1, k, (ukca_mode_setup::mode_cor_sol - 1));  // hand: lines 1577-1582
  }
  if ((!(aaod_ukca_cor_sol.p == nullptr))) {
    for (k = 1; k <= npd_ukca_aod_wavel; ++k) aaod_ukca_cor_sol(((map_aod_wavel(1) + k) - 1)) = aaod_ukca_all_modes(1, k, (ukca_mode_setup::mode_cor_sol - 1));  // hand: lines 1586-1591
  }
  if ((!(aod_ukca_ait_ins.p == nullptr))) {
    for (k = 1; k <= npd_ukca_aod_wavel; ++k) aod_ukca_ait_ins(((map_aod_wavel(1) + k) - 1)) = aod_ukca_all_modes(1, k, (ukca_mode_setup::mode_ait_insol - 1));  // hand: lines 1599-1604
  }
  if ((!(aaod_ukca_ait_ins.p == nullptr))) {
    for (k = 1; k <= npd_ukca_aod_wavel; ++k) aaod_ukca_ait_ins(((map_aod_wavel(1) + k) - 1)) = aaod_ukca_all_modes(1, k, (ukca_mode_setup::mode_ait_insol - 1));  // hand: lines 1608-1613
  }
  if ((!(aod_ukca_acc_ins.p == nullptr))) {
    for (k = 1; k <= npd_ukca_aod_wavel; ++k) aod_ukca_acc_ins(((map_aod_wavel(1) + k) - 1)) = aod_ukca_all_modes(1, k, (ukca_mode_setup::mode_acc_insol - 1));  // hand: lines 1621-1626
  }
  if ((!(aaod_ukca_acc_ins.p == nullptr))) {
    for (k = 1; k <= npd_ukca_aod_wavel; ++k) aaod_ukca_acc_ins(((map_aod_wavel(1) + k) - 1)) = aaod_ukca_all_modes(1, k, (ukca_mode_setup::mode_acc_insol - 1));  // hand: lines 1630-1635
  }
  if ((!(aod_ukca_cor_ins.p == nullptr))) {
    for (k = 1; k <= npd_ukca_aod_wavel; ++k) aod_ukca_cor_ins(((map_aod_wavel(1) + k) - 1)) = aod_ukca_all_modes(1, k, (ukca_mode_setup::mode_cor_insol - 1));  // hand: lines 1643-1648
  }
  if ((!(aaod_ukca_cor_ins.p == nullptr))) {
    for (k = 1; k <= npd_ukca_aod_wavel; ++k) aaod_ukca_cor_ins(((map_aod_wavel(1) + k) - 1)) = aaod_ukca_all_modes(1, k, (ukca_mode_setup::mode_cor_insol - 1));  // hand: lines 1652-1657
  }
  ukca_modal_wtv = decltype(ukca_modal_wtv)();
  ukca_modal_vol = decltype(ukca_modal_vol)();
  ukca_modal_rho = decltype(ukca_modal_rho)();
  ukca_modal_nbr = decltype(ukca_modal_nbr)();
  ukca_wet_diam = decltype(ukca_wet_diam)();
  ukca_dry_diam = decltype(ukca_dry_diam)();
  ukca_mix_ratio = decltype(ukca_mix_ratio)();
  ukca_comp_vol = decltype(ukca_comp_vol)();
  aaod_ukca_all_modes = decltype(aaod_ukca_all_modes)();
  sod_ukca_all_modes = decltype(sod_ukca_all_modes)();
  aod_ukca_all_modes = decltype(aod_ukca_all_modes)();
  aer_sw_asymmetry_radaer = decltype(aer_sw_asymmetry_radaer)();
  aer_sw_scattering_radaer = decltype(aer_sw_scattering_radaer)();
  aer_sw_absorption_radaer = decltype(aer_sw_absorption_radaer)();
  aer_lw_asymmetry_radaer = decltype(aer_lw_asymmetry_radaer)();
  aer_lw_scattering_radaer = decltype(aer_lw_scattering_radaer)();
  aer_lw_absorption_radaer = decltype(aer_lw_absorption_radaer)();
  ukca_mode_mix_ratio = decltype(ukca_mode_mix_ratio)();
}

}  // namespace lfric::physics::uk
