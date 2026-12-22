// ukca_radaer_lfric_api_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "ukca/gen/ukca_radaer_lfric_api_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"
#include "ukca/host/qsat_mod.hpp"
#include "ukca/modules/ukca_mode_setup.hpp"
#include "ukca/modules/ukca_radaer_lfric_saved_mod.hpp"
#include "ukca/gen/ukca_radaer_prepare.hpp"
#include "ukca/gen/ukca_radaer_band_average.hpp"
#include "ukca/hand/ukca_radaer_compute_aod.hpp"  // hand

namespace lfric::physics::uk {

// ukca_radaer_lfric_interface (ukca_radaer_lfric_api_mod.f90 lines 33-936)
void ukca_radaer_lfric_interface(int npd_profile, int npd_layer, int npd_exclude_lw, int npd_exclude_sw, int npd_ukca_aod_wavel, int ncp_max_x_nmodes, int n_radaer_mode, int n_sw_band, int n_lw_band, int* sw_n_band_exclude_p, int* lw_n_band_exclude_p, int* sw_index_exclude_p, int* lw_index_exclude_p, int n_ukca_mode, int n_ukca_cpnt, int nd_prof_ssa, int nd_layr_ssa, int nd_band_ssa, lg l_exclude_lw, lg l_exclude_sw, double* ukca_dry_diam_p, double* ukca_wet_diam_p, double* ukca_comp_vol_p, double* ukca_modal_vol_p, double* ukca_modal_rho_p, double* ukca_modal_wtv_p, lg l_inverted, lg l_sustrat, int i_ukca_radaer_prescribe_ssa, int* trindxrad_p, lg l_any_lit_points, double* ukca_radaer_presc_ssa_p, double* ukca_mix_ratio_p, double* ukca_modal_nbr_p, double* p_theta_levels_p, double* t_theta_levels_p, lg l_aod_ukca_ait_sol, lg l_aaod_ukca_ait_sol, lg l_aod_ukca_acc_sol, lg l_aaod_ukca_acc_sol, lg l_aod_ukca_cor_sol, lg l_aaod_ukca_cor_sol, lg l_aod_ukca_ait_ins, lg l_aaod_ukca_ait_ins, lg l_aod_ukca_acc_ins, lg l_aaod_ukca_acc_ins, lg l_aod_ukca_cor_ins, lg l_aaod_ukca_cor_ins, double* d_mass_theta_levels_p, double* ukca_mode_mix_ratio_p, double* aer_lw_absorption_p, double* aer_sw_absorption_p, double* aer_lw_scattering_p, double* aer_sw_scattering_p, double* aer_lw_asymmetry_p, double* aer_sw_asymmetry_p, double* aod_ukca_all_modes_p, double* aaod_ukca_all_modes_p) {
  using ukca_mode_setup::i_ukca_bc_tuned;
  using ukca_mode_setup::i_ukca_tune_bc_off;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::ncp_max;
  using ukca_radaer_lfric_saved_mod::ukca_radaer_lfric;
  V1<int> sw_n_band_exclude{sw_n_band_exclude_p, 1};
  V1<int> lw_n_band_exclude{lw_n_band_exclude_p, 1};
  V2<int> sw_index_exclude{sw_index_exclude_p, 1, (npd_exclude_sw), 1, (n_sw_band)};
  V2<int> lw_index_exclude{lw_index_exclude_p, 1, (npd_exclude_lw), 1, (n_lw_band)};
  V3<double> ukca_dry_diam{ukca_dry_diam_p, 1, (npd_profile), 1, (npd_layer), 1, (n_ukca_mode)};
  V3<double> ukca_wet_diam{ukca_wet_diam_p, 1, (npd_profile), 1, (npd_layer), 1, (n_ukca_mode)};
  V3<double> ukca_comp_vol{ukca_comp_vol_p, 1, (n_ukca_cpnt), 1, (npd_profile), 1, (npd_layer)};
  V3<double> ukca_modal_vol{ukca_modal_vol_p, 1, (npd_profile), 1, (npd_layer), 1, (n_ukca_mode)};
  V3<double> ukca_modal_rho{ukca_modal_rho_p, 1, (npd_profile), 1, (npd_layer), 1, (n_ukca_mode)};
  V3<double> ukca_modal_wtv{ukca_modal_wtv_p, 1, (npd_profile), 1, (npd_layer), 1, (n_ukca_mode)};
  V1<int> trindxrad{trindxrad_p, 1};
  V3<double> ukca_radaer_presc_ssa{ukca_radaer_presc_ssa_p, 1, (nd_prof_ssa), 1, (nd_layr_ssa), 1, (nd_band_ssa)};
  V3<double> ukca_mix_ratio{ukca_mix_ratio_p, 1, (n_ukca_cpnt), 1, (npd_profile), 1, (npd_layer)};
  V3<double> ukca_modal_nbr{ukca_modal_nbr_p, 1, (n_ukca_cpnt), 1, (npd_profile), 1, (npd_layer)};
  V2<double> p_theta_levels{p_theta_levels_p, 1, (npd_profile), 1, (npd_layer)};
  V2<double> t_theta_levels{t_theta_levels_p, 1, (npd_profile), 1, (npd_layer)};
  V2<double> d_mass_theta_levels{d_mass_theta_levels_p, 1, (npd_profile), 1, (npd_layer)};
  V3<double> ukca_mode_mix_ratio{ukca_mode_mix_ratio_p, 1, (npd_profile), 1, (npd_layer), 1, (n_radaer_mode)};
  V4<double> aer_lw_absorption{aer_lw_absorption_p, 1, (npd_profile), 1, (npd_layer), 1, (n_radaer_mode), 1, (n_lw_band)};
  V4<double> aer_sw_absorption{aer_sw_absorption_p, 1, (npd_profile), 1, (npd_layer), 1, (n_radaer_mode), 1, (n_sw_band)};
  V4<double> aer_lw_scattering{aer_lw_scattering_p, 1, (npd_profile), 1, (npd_layer), 1, (n_radaer_mode), 1, (n_lw_band)};
  V4<double> aer_sw_scattering{aer_sw_scattering_p, 1, (npd_profile), 1, (npd_layer), 1, (n_radaer_mode), 1, (n_sw_band)};
  V4<double> aer_lw_asymmetry{aer_lw_asymmetry_p, 1, (npd_profile), 1, (npd_layer), 1, (n_radaer_mode), 1, (n_lw_band)};
  V4<double> aer_sw_asymmetry{aer_sw_asymmetry_p, 1, (npd_profile), 1, (npd_layer), 1, (n_radaer_mode), 1, (n_sw_band)};
  V3<double> aod_ukca_all_modes{aod_ukca_all_modes_p, 1, (npd_profile), 1, (npd_ukca_aod_wavel), 1, (n_ukca_mode)};
  V3<double> aaod_ukca_all_modes{aaod_ukca_all_modes_p, 1, (npd_profile), 1, (npd_ukca_aod_wavel), 1, (n_ukca_mode)};
  const lg l_nitrate = false;
  const lg l_cornarrow_ins = false;
  const int i_ukca_tune_bc = i_ukca_bc_tuned;
  const int i_glomap_clim_tune_bc = i_ukca_tune_bc_off;
  const int ip_infra_red = 2;
  const int ip_solar = 1;
  const lg soluble_wanted = true;
  const lg soluble_unwanted = false;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_RADAER_LFRIC_INTERFACE";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] A3<double> ukca_modal_number(1, npd_profile, 1, npd_layer, 1, n_ukca_mode);
  [[maybe_unused]] A2<double> aod_ukca_this_mode(1, npd_profile, 1, npd_ukca_aod_wavel);
  [[maybe_unused]] A2<double> aaod_ukca_this_mode(1, npd_profile, 1, npd_ukca_aod_wavel);
  [[maybe_unused]] A2<double> sod_ukca_this_mode(1, npd_profile, 1, npd_ukca_aod_wavel);
  [[maybe_unused]] A2<int> i_cpnt_index(1, ncp_max, 1, nmodes);
  [[maybe_unused]] A1<int> i_cpnt_type(1, ncp_max_x_nmodes);
  [[maybe_unused]] A1<int> i_mode_type(1, nmodes);
  [[maybe_unused]] A1<int> n_cpnt_in_mode(1, nmodes);
  [[maybe_unused]] A1<lg> l_soluble(1, nmodes);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  for (int _i2 = 1; _i2 <= nmodes; ++_i2)
    for (int _i1 = 1; _i1 <= ncp_max; ++_i1)
      i_cpnt_index(_i1, _i2) = ukca_radaer_lfric.i_cpnt_index((_i1 - (1) + (ukca_radaer_lfric.i_cpnt_index.lb(1))), (_i2 - (1) + (ukca_radaer_lfric.i_cpnt_index.lb(2))));
  for (int _i3 = 1; _i3 <= ncp_max_x_nmodes; ++_i3)
    i_cpnt_type(_i3) = ukca_radaer_lfric.i_cpnt_type((_i3 - (1) + (ukca_radaer_lfric.i_cpnt_type.lb(1))));
  for (int _i4 = 1; _i4 <= nmodes; ++_i4)
    i_mode_type(_i4) = ukca_radaer_lfric.i_mode_type((_i4 - (1) + (ukca_radaer_lfric.i_mode_type.lb(1))));
  for (int _i5 = 1; _i5 <= nmodes; ++_i5)
    n_cpnt_in_mode(_i5) = ukca_radaer_lfric.n_cpnt_in_mode((_i5 - (1) + (ukca_radaer_lfric.n_cpnt_in_mode.lb(1))));
  for (int _i6 = 1; _i6 <= nmodes; ++_i6)
    l_soluble(_i6) = ukca_radaer_lfric.l_soluble((_i6 - (1) + (ukca_radaer_lfric.l_soluble.lb(1))));
  ukca_radaer_prepare(npd_profile, npd_layer, n_ukca_mode, n_ukca_cpnt, npd_profile, npd_layer, n_radaer_mode, nmodes, ncp_max, ptr(i_cpnt_index), ptr(n_cpnt_in_mode), ptr(ukca_mix_ratio), ptr(ukca_modal_nbr), ptr(p_theta_levels), ptr(t_theta_levels), ptr(ukca_mode_mix_ratio), ptr(ukca_modal_number));
  ukca_radaer_band_average(npd_profile, npd_layer, n_radaer_mode, n_lw_band, npd_exclude_lw, n_lw_band, ip_infra_red, l_exclude_lw, ptr(lw_n_band_exclude), ptr(lw_index_exclude), npd_profile, npd_layer, n_ukca_mode, n_ukca_cpnt, nd_prof_ssa, nd_layr_ssa, nd_band_ssa, nmodes, ncp_max, ncp_max_x_nmodes, ptr(i_cpnt_index), ptr(i_cpnt_type), ptr(i_mode_type), l_nitrate, ptr(l_soluble), l_sustrat, l_cornarrow_ins, ptr(n_cpnt_in_mode), ptr(ukca_mode_mix_ratio), ptr(ukca_modal_number), ptr(ukca_dry_diam), ptr(ukca_wet_diam), ptr(ukca_comp_vol), ptr(ukca_modal_vol), ptr(ukca_modal_rho), ptr(ukca_modal_wtv), l_inverted, i_ukca_radaer_prescribe_ssa, ptr(trindxrad), ptr(ukca_radaer_presc_ssa), i_ukca_tune_bc, i_glomap_clim_tune_bc, ptr(aer_lw_absorption), ptr(aer_lw_scattering), ptr(aer_lw_asymmetry));
  if (l_any_lit_points) {
    ukca_radaer_band_average(npd_profile, npd_layer, n_radaer_mode, n_sw_band, npd_exclude_sw, n_sw_band, ip_solar, l_exclude_sw, ptr(sw_n_band_exclude), ptr(sw_index_exclude), npd_profile, npd_layer, n_ukca_mode, n_ukca_cpnt, nd_prof_ssa, nd_layr_ssa, nd_band_ssa, nmodes, ncp_max, ncp_max_x_nmodes, ptr(i_cpnt_index), ptr(i_cpnt_type), ptr(i_mode_type), l_nitrate, ptr(l_soluble), l_sustrat, l_cornarrow_ins, ptr(n_cpnt_in_mode), ptr(ukca_mode_mix_ratio), ptr(ukca_modal_number), ptr(ukca_dry_diam), ptr(ukca_wet_diam), ptr(ukca_comp_vol), ptr(ukca_modal_vol), ptr(ukca_modal_rho), ptr(ukca_modal_wtv), l_inverted, i_ukca_radaer_prescribe_ssa, ptr(trindxrad), ptr(ukca_radaer_presc_ssa), i_ukca_tune_bc, i_glomap_clim_tune_bc, ptr(aer_sw_absorption), ptr(aer_sw_scattering), ptr(aer_sw_asymmetry));
  }
  // hand: the call of ukca_radaer_compute_aod and the two copies of its results that the six blocks below share
  const auto compute_aod = [&](const int type_wanted, const lg soluble, const int m) {
    ukca_radaer_compute_aod(npd_profile, npd_layer, n_ukca_mode, n_ukca_cpnt, npd_ukca_aod_wavel, nmodes, ncp_max, ncp_max_x_nmodes, ptr(i_cpnt_index), ptr(i_cpnt_type), ptr(n_cpnt_in_mode), l_nitrate, ptr(l_soluble), l_sustrat, ptr(i_mode_type), l_cornarrow_ins, ptr(ukca_dry_diam), ptr(ukca_wet_diam), ptr(d_mass_theta_levels), ptr(ukca_comp_vol), ptr(ukca_modal_vol), ptr(ukca_modal_rho), ptr(ukca_modal_wtv), ptr(ukca_mode_mix_ratio), ptr(ukca_modal_number), type_wanted, soluble, i_ukca_radaer_prescribe_ssa, ptr(trindxrad), ptr(aod_ukca_this_mode), ptr(sod_ukca_this_mode), ptr(aaod_ukca_this_mode), npd_profile, npd_layer, n_radaer_mode, npd_ukca_aod_wavel);
    for (int kk = 1; kk <= npd_ukca_aod_wavel; ++kk)
      for (int ii = 1; ii <= npd_profile; ++ii) aod_ukca_all_modes(ii, kk, m) = aod_ukca_this_mode(ii, kk);
    for (int kk = 1; kk <= npd_ukca_aod_wavel; ++kk)
      for (int ii = 1; ii <= npd_profile; ++ii) aaod_ukca_all_modes(ii, kk, m) = aaod_ukca_this_mode(ii, kk);
  };
  if ((l_aod_ukca_ait_sol || l_aaod_ukca_ait_sol)) {
    compute_aod(ukca_mode_setup::ip_ukca_mode_aitken, soluble_wanted, ukca_mode_setup::mode_ait_sol - 1);  // hand: lines 460-531
  }
  if ((l_aod_ukca_acc_sol || l_aaod_ukca_acc_sol)) {
    compute_aod(ukca_mode_setup::ip_ukca_mode_accum, soluble_wanted, ukca_mode_setup::mode_acc_sol - 1);  // hand: lines 540-611
  }
  if ((l_aod_ukca_cor_sol || l_aaod_ukca_cor_sol)) {
    compute_aod(ukca_mode_setup::ip_ukca_mode_coarse, soluble_wanted, ukca_mode_setup::mode_cor_sol - 1);  // hand: lines 620-691
  }
  if ((l_aod_ukca_ait_ins || l_aaod_ukca_ait_ins)) {
    compute_aod(ukca_mode_setup::ip_ukca_mode_aitken, soluble_unwanted, ukca_mode_setup::mode_ait_insol - 1);  // hand: lines 700-771
  }
  if ((l_aod_ukca_acc_ins || l_aaod_ukca_acc_ins)) {
    compute_aod(ukca_mode_setup::ip_ukca_mode_accum, soluble_unwanted, ukca_mode_setup::mode_acc_insol - 1);  // hand: lines 780-851
  }
  if ((l_aod_ukca_cor_ins || l_aaod_ukca_cor_ins)) {
    compute_aod(ukca_mode_setup::ip_ukca_mode_coarse, soluble_unwanted, ukca_mode_setup::mode_cor_insol - 1);  // hand: lines 859-930
  }
}

}  // namespace lfric::physics::uk
