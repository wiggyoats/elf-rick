// ukca_radaer_ri_calc_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_radaer_ri_calc(int nmodes, int ncp_max, int ncp_max_x_nmodes, int* i_cpnt_index_p, int* i_cpnt_type_p, int* n_cpnt_in_mode_p, lg l_nitrate, lg* l_soluble_p, lg l_sustrat, double* refr_real_p, double* refr_imag_p, double* ukca_cpnt_volume_p, double ukca_modal_volume, double ukca_water_volume, int i_mode, int n_ukca_cpnt, lg l_in_stratosphere, int i_ukca_tune_bc, int i_glomap_clim_tune_bc, int i_ukca_radaer_prescribe_ssa, double& re_m, double& im_m);

}  // namespace lfric::physics::uk
