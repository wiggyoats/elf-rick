// triple_column (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"
#include "physics/socrates/def_ss_prop.hpp"

namespace lfric::physics {

void triple_column(int& ierr, strctrl& control, strbound& bound, int n_profile, int n_layer, int i_2stream, int i_solver, int i_scatter_method, lg l_scale_solar, double* adjust_solar_ke_p, int isolir, double* diff_planck_p, lg l_ir_source_quad, double* diff_planck_2_p, double* flux_inc_down_p, double* flux_inc_direct_p, double* sec_0_p, double* diffuse_albedo_p, double* direct_albedo_p, double* d_planck_flux_surface_p, strsphgeo& sph, str_ss_prop& ss_prop, int n_cloud_top, int n_cloud_type, double* frac_cloud_p, int n_region, int* i_region_cloud_p, double* frac_region_p, double* w_free_p, double* w_cloud_p, double* cloud_overlap_p, double* flux_direct_p, double* flux_total_p, lg l_clear, int i_solver_clear, double* flux_direct_clear_p, double* flux_total_clear_p, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_max_order, int nd_source_coeff, int nd_cloud_type, int nd_region, int nd_overlap_coeff);

}  // namespace lfric::physics
