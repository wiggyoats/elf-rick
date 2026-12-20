// single_scattering_all (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_ss_prop.hpp"

namespace lfric::physics {

void single_scattering_all(int i_scatter_method_band, int n_profile, int n_layer, double* d_mass_p, lg l_cloud, int n_cloud_top, int n_cloud_type, str_ss_prop& ss_prop, double* k_gas_abs_p, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct);

}  // namespace lfric::physics
