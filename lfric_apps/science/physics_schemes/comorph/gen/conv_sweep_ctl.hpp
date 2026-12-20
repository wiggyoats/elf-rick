// conv_sweep_ctl (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void conv_sweep_ctl(int n_fields_tot, int n_conv_types, int n_conv_layers, int max_points, int ij_first, int ij_last, lg l_tracer, lg l_down, lg l_fallback, lg l_output_fallback, grid_type& grid, double* layer_mass_p, turb_type& turb, fields_type& fields, double* virt_temp_p, double* virt_temp_half_p, parcel_type* par_gen_p, A3<res_source_type>& res_source, A4<float>& fields_2d, draft_diags_type& draft_diags, draft_diags_super_type& draft_diags_super, A3<parcel_type>& fallback_par_gen);

}  // namespace lfric::physics::cm
