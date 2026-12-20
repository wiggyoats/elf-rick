// ukca_radaer_lfric_api_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_radaer_lfric_interface(int npd_profile, int npd_layer, int npd_exclude_lw, int npd_exclude_sw, int npd_ukca_aod_wavel, int ncp_max_x_nmodes, int n_radaer_mode, int n_sw_band, int n_lw_band, int* sw_n_band_exclude_p, int* lw_n_band_exclude_p, int* sw_index_exclude_p, int* lw_index_exclude_p, int n_ukca_mode, int n_ukca_cpnt, int nd_prof_ssa, int nd_layr_ssa, int nd_band_ssa, lg l_exclude_lw, lg l_exclude_sw, double* ukca_dry_diam_p, double* ukca_wet_diam_p, double* ukca_comp_vol_p, double* ukca_modal_vol_p, double* ukca_modal_rho_p, double* ukca_modal_wtv_p, lg l_inverted, lg l_sustrat, int i_ukca_radaer_prescribe_ssa, int* trindxrad_p, lg l_any_lit_points, double* ukca_radaer_presc_ssa_p, double* ukca_mix_ratio_p, double* ukca_modal_nbr_p, double* p_theta_levels_p, double* t_theta_levels_p, lg l_aod_ukca_ait_sol, lg l_aaod_ukca_ait_sol, lg l_aod_ukca_acc_sol, lg l_aaod_ukca_acc_sol, lg l_aod_ukca_cor_sol, lg l_aaod_ukca_cor_sol, lg l_aod_ukca_ait_ins, lg l_aaod_ukca_ait_ins, lg l_aod_ukca_acc_ins, lg l_aaod_ukca_acc_ins, lg l_aod_ukca_cor_ins, lg l_aaod_ukca_cor_ins, double* d_mass_theta_levels_p, double* ukca_mode_mix_ratio_p, double* aer_lw_absorption_p, double* aer_sw_absorption_p, double* aer_lw_scattering_p, double* aer_sw_scattering_p, double* aer_lw_asymmetry_p, double* aer_sw_asymmetry_p, double* aod_ukca_all_modes_p, double* aaod_ukca_all_modes_p);

}  // namespace lfric::physics::uk
