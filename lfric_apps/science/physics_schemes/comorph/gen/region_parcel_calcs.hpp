// region_parcel_calcs (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void region_parcel_calcs(int n_points, int n_points_super, int n_conv_types, int nc, int* index_ic_p, int i_region, lg l_down, cmpr_type& cmpr_init, int k, float* grid_k_p, float* grid_next_p, float* grid_kpdk_p, float* fields_k_p, float* frac_r_k_p, float* temperature_r_k_p, float* q_vap_r_k_p, float* q_cond_loc_k_p, float* virt_temp_k_p, float* virt_temp_kpdk_p, float* cloudfracs_k_p, float* layer_mass_k_p, float* par_radius_p, float* frac_r_t_p, float* rhpert_t_p, float* turb_tl_p, float* turb_qt_p, float* delta_temp_neut_p, float* delta_qvap_neut_p, int& nc2, int* index_ic2_p, float* init_mass_t_p, float* fields_par_p, float* pert_tl_t_p, float* pert_qt_t_p, genesis_diags_type& genesis_diags, float* diags_super_p);

}  // namespace lfric::physics::cm
