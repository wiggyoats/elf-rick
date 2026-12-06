// mcica_column (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"
#include "physics/socrates/def_ss_prop.hpp"

namespace lfric::physics {

void mcica_column(int& ierr, strctrl& control, strcld& cld, strbound& bound, int n_profile, int n_layer, int i_2stream, int i_solver, int i_scatter_method, lg l_scale_solar, double* adjust_solar_ke_p, int isolir, double* diff_planck_p, lg l_ir_source_quad, double* diff_planck_2_p, double* flux_inc_down_p, double* flux_inc_direct_p, double* sec_0_p, double* diffuse_albedo_p, double* direct_albedo_p, double* d_planck_flux_surface_p, strsphgeo& sph, str_ss_prop& ss_prop, int n_cloud_top, int index_subcol, double* flux_direct_p, double* flux_total_p, lg l_actinic, double* actinic_flux_p, lg l_clear, double* flux_direct_clear_p, double* flux_total_clear_p, double* actinic_flux_clear_p, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_source_coeff, int nd_cloud_type);

}  // namespace lfric::physics
