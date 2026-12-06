// opt_prop_inhom_corr_cairns (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void opt_prop_inhom_corr_cairns(int n_layer, int n_cloud_top, int* n_cloud_profile_p, int* i_cloud_profile_p, lg l_rescale, int n_order_forward, double* rel_var_dens_p, double* k_ext_tot_cloud_p, double* k_ext_scat_cloud_p, double* phase_fnc_cloud_p, double* forward_scatter_cloud_p, int nd_profile, int nd_layer, int id_ct);

}  // namespace lfric::physics
