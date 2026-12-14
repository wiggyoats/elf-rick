// ukca_radaer_band_average (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_radaer_band_average(int npd_profile, int npd_layer, int npd_aerosol_mode, int npd_band, int npd_exclude, int n_band, int isolir, lg l_exclude, int* n_band_exclude_p, int* index_exclude_p, int n_profile, int n_layer, int n_ukca_mode, int n_ukca_cpnt, int npd_prof_ssa, int npd_layr_ssa, int npd_band_ssa, int nmodes, int ncp_max, int ncp_max_x_nmodes, int* i_cpnt_index_p, int* i_cpnt_type_p, int* i_mode_type_p, lg l_nitrate, lg* l_soluble_p, lg l_sustrat, lg l_cornarrow_ins, int* n_cpnt_in_mode_p, double* ukca_modal_mmr_p, double* ukca_modal_number_p, double* ukca_dry_diam_p, double* ukca_wet_diam_p, double* ukca_cpnt_volume_p, double* ukca_modal_volume_p, double* ukca_modal_density_p, double* ukca_water_volume_p, lg l_inverted, int i_ukca_radaer_prescribe_ssa, int* trindxrad_p, double* ukca_radaer_presc_ssa_p, int i_ukca_tune_bc, int i_glomap_clim_tune_bc, double* ukca_absorption_p, double* ukca_scattering_p, double* ukca_asymmetry_p);

}  // namespace lfric::physics::uk
