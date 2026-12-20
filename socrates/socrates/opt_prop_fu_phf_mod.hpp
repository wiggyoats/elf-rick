// opt_prop_fu_phf_mod (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void opt_prop_fu_phf(int id_ct, int first_layer, int last_layer, Fa<int, 1> n_cloud_profile_a, Fa<int, 2> i_cloud_profile_a, Fa<double, 1> cloud_parameter_a, Fa<double, 2> cond_mass_frac_a, Fa<double, 2> dim_char_a, Fa<double, 2> k_ext_tot_a, Fa<double, 2> k_ext_scat_a, Fa<double, 2> asymmetry_a, Fa<double, 3> phase_fnc_weighted_a, Fa<double, 2> forward_scat_weighted_a);

}  // namespace lfric::physics
