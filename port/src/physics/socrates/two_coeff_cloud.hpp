// two_coeff_cloud (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"

namespace lfric::physics {

void two_coeff_cloud(int& ierr, strctrl& control, int n_profile, int i_layer_first, int i_layer_last, int i_2stream, int n_source_coeff, int n_cloud_type, double* frac_cloud_p, double* phase_fnc_cloud_p, double* omega_cloud_p, double* tau_cloud_dir_p, double* tau_cloud_p, int isolir, double* sec_0_p, strsphgeo& sph, double* trans_cloud_p, double* reflect_cloud_p, double* trans_0_cloud_dir_p, double* trans_0_cloud_p, double* source_coeff_cloud_p, int nd_profile, int nd_layer, int id_ct, int nd_max_order, int nd_source_coeff, int nd_cloud_type);

}  // namespace lfric::physics
