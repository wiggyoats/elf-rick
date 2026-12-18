// ukca_radaer_prepare (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_radaer_prepare(int n_profile, int n_layer, int n_ukca_mode, int n_ukca_cpnt, int npd_profile, int npd_layer, int npd_aerosol_mode, int nmodes, int ncp_max, int* i_cpnt_index_p, int* n_cpnt_in_mode_p, double* ukca_mix_ratio_p, double* ukca_modal_nbr_p, double* pressure_p, double* temperature_p, double* ukca_modal_mixr_p, double* ukca_modal_number_p);

}  // namespace lfric::physics::uk
