// two_coeff_region (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"

namespace lfric::physics {

void two_coeff_region(int& ierr, strctrl& control, int n_profile, int n_layer, int n_cloud_top, int i_2stream, int n_source_coeff, int n_cloud_type, double* frac_cloud_p, int n_region, int* i_region_cloud_p, double* frac_region_p, double* phase_fnc_clr_p, double* omega_clr_p, double* tau_clr_dir_p, double* tau_clr_p, double* phase_fnc_p, double* omega_p, double* tau_dir_p, double* tau_p, int isolir, double* sec_0_p, strsphgeo& sph, double* trans_p, double* reflect_p, double* trans_0_dir_p, double* trans_0_p, double* source_coeff_p, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_max_order, int nd_source_coeff, int nd_cloud_type, int nd_region);

}  // namespace lfric::physics
