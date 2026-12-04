// column_solver (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"

namespace lfric::physics {

void column_solver(int& ierr, strctrl& control, strbound& bound, strsphcommon& sph_common, strsphcomp& sph_comp, int n_profile, int n_layer, int i_scatter_method, int i_solver_clear, double* trans_p, double* reflect_p, double* trans_0_dir_p, double* trans_0_p, double* source_coeff_p, int isolir, double* flux_inc_direct_p, double* flux_inc_down_p, double* s_down_p, double* s_up_p, double* albedo_surface_diff_p, double* albedo_surface_dir_p, double* d_planck_flux_surface_p, lg l_scale_solar, double* adjust_solar_ke_p, double* flux_direct_p, double* flux_total_p, int nd_profile, int nd_layer, int nd_source_coeff);

}  // namespace lfric::physics
