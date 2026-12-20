// homog_conv_bl_ctl (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void homog_conv_bl_ctl(int n_conv_types, int n_conv_layers, int max_points, int ij_first, int ij_last, int n_fields_tot, lg l_down, grid_type& grid, fields_type& fields_np1, double* layer_mass_p, parcel_type* par_bl_top_p, turb_type& turb, res_source_type* res_source_p);

}  // namespace lfric::physics::cm
