// core_combine (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void core_combine(int n_points_a, int n_points_m, int* index_ic_p, int n_points_super_a, int n_points_super_m, int i_field_first, int i_field_last, lg l_down, float* core_a_fields_p, float* core_m_fields_p, float* edge_a_virt_temp_p, float* edge_m_virt_temp_p);

}  // namespace lfric::physics::cm
