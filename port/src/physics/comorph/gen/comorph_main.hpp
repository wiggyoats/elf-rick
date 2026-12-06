// comorph_main (CoMorph)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"

namespace lfric::physics::cm {

void comorph_main(int max_points, int ij_first, int ij_last, int n_fields_tot, lg l_tracer, grid_type& grid, turb_type& turb, cloudfracs_type& cloudfracs, fields_type& fields, double* layer_mass_p, double* virt_temp_n_p, double* virt_temp_np1_p, double* virt_temp_half_p, lg* l_init_poss_p, comorph_diags_type& comorph_diags);

}  // namespace lfric::physics::cm
