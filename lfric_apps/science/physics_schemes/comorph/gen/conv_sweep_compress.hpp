// conv_sweep_compress (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void conv_sweep_compress(int k, int k_next, int dk, int max_points, int ij_first, int ij_last, int n_fields_tot, lg l_to_full_level, cmpr_type& cmpr, grid_type& grid, turb_type& turb, fields_type& fields, double* virt_temp_p, double* virt_temp_half_p, double* layer_mass_p, float* sum_massflux_p, float* delta_tv_p, lg* l_within_bl_p, float* grid_k_super_p, float* grid_half_super_p, float* env_k_fields_p, float* env_k_super_p, float* env_half_super_p, float* layer_mass_step_p, float* frac_level_step_p, float* delta_tv_cmpr_p, float* sum_massflux_cmpr_p, int* index_ij_p);

}  // namespace lfric::physics::cm
