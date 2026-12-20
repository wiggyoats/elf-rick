// fields_type_mod (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void fields_nullify(fields_type& fields);
void fields_set_addresses();
void fields_list_make(lg l_tracer, fields_type& fields);
void fields_list_clear(fields_type& fields);
void fields_k_conserved_vars(int n_points, int n_points_super, int n_fields_tot, lg l_reverse, float* fields_k_super_p);
void fields_k_pressure_adjust(int n_points, int n_points_fields, int n_fields_tot, float* pressure_1_p, float* pressure_2_p, float* fields_k_super_p);

}  // namespace lfric::physics::cm
