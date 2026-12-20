// init_mass_moist_frac (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void init_mass_moist_frac(int n_points, int n_points_super, lg l_tracer, int n_fields_tot, cmpr_type& cmpr_init, int k, lg* l_within_bl_p, float* layer_mass_k_p, float* turb_len_k_p, float* par_radius_amp_p, float* turb_kmh_p, float* turb_kph_p, float* grid_km1_p, float* grid_kmh_p, float* grid_k_p, float* grid_kph_p, float* grid_kp1_p, float* fields_km1_p, float* fields_k_p, float* fields_kp1_p, float* cloudfracs_k_p, float* virt_temp_km1_p, float* virt_temp_k_p, float* virt_temp_kp1_p, parcel_type* updraft_par_gen_p, parcel_type* dndraft_par_gen_p, genesis_diags_type& genesis_diags, float* diags_super_p);

}  // namespace lfric::physics::cm
