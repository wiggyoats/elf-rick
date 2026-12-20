// set_par_fields (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void set_par_fields(int n_points, int n_points_super, int n_fields_tot, cmpr_type& cmpr_init, int k, lg l_tracer, lg l_down, int i_type, float* fields_k_p, float* frac_r_k_p, float* par_radius_amp_p, float* turb_pert_k_p, float* turb_len_k_p, float* par_gen_par_p, float* par_gen_mean_p, float* par_gen_core_p, float* rhpert_t_p, float* frac_r_t_p);

}  // namespace lfric::physics::cm
