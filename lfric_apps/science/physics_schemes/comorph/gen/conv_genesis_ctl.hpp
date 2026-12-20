// conv_genesis_ctl (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void conv_genesis_ctl(int max_points, int ij_first, int ij_last, int n_fields_tot, lg l_tracer, grid_type& grid, turb_type& turb, cloudfracs_type& cloudfracs, fields_type& fields, double* layer_mass_p, double* virt_temp_n_p, lg* l_init_poss_p, int& n_updraft_layers, A3<parcel_type>& updraft_par_gen, int& n_dndraft_layers, A3<parcel_type>& dndraft_par_gen, genesis_diags_type& genesis_diags);

}  // namespace lfric::physics::cm
