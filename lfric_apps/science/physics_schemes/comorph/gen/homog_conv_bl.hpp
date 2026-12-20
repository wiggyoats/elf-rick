// homog_conv_bl (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void homog_conv_bl(int n_points_top, int n_conv_types, int n_conv_layers, int n_fields_tot, lg l_down, int i_type, int i_layr, int k_bl_top, int ij_first, int ij_last, int* index_ic_p, grid_type& grid, fields_type& fields_np1, double* layer_mass_p, int* lbz_p, int* ubz_p, double* z_bl_top_p, cmpr_type& par_bl_top_cmpr, float* par_bl_top_massflux_p, float* par_bl_top_fields_p, res_source_type* res_source_p);

}  // namespace lfric::physics::cm
