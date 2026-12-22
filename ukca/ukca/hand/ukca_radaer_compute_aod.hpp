// ukca_radaer_compute_aod_mod (UKCA): the modal aerosol optical depths of the RADAER diagnostics.
#pragma once

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"

namespace lfric::physics::uk {

// Arguments as the Fortran's, without the prescribed single-scattering albedo field and its dimensions (npd_prof_ssa, npd_layr_ssa,
// npd_naod_ssa, ukca_radaer_presc_ssa_aod): prescribing it is not ported, here as in ukca_radaer_band_average.
void ukca_radaer_compute_aod(int n_profile, int n_layer, int n_ukca_mode, int n_ukca_cpnt, int n_aod_wavel, int nmodes, int ncp_max, int ncp_max_x_nmodes,
                             int* i_cpnt_index_p, int* i_cpnt_type_p, int* n_cpnt_in_mode_p, lg l_nitrate, lg* l_soluble_p, lg l_sustrat, int* i_mode_type_p,
                             lg l_cornarrow_ins, double* ukca_dry_p, double* ukca_wet_p, double* d_mass_p, double* ukca_cpnt_volume_p,
                             double* ukca_modal_volume_p, double* ukca_modal_density_p, double* ukca_water_volume_p, double* ukca_modal_mmr_p,
                             double* ukca_modal_number_p, int type_wanted, lg soluble_wanted, int i_ukca_radaer_prescribe_ssa, int* trindxrad_p,
                             double* ukca_modal_aod_p, double* ukca_modal_strat_aod_p, double* ukca_modal_aaod_p, int npd_profile, int npd_layer,
                             int npd_aerosol_mode, int npd_aod_wavel);

}  // namespace lfric::physics::uk
