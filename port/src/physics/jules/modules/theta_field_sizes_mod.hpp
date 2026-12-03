// Mirror of theta_field_sizes (UM): t_i_length, t_j_length (= row_length, rows). The jules_exp
// algorithm calls um_sizes_init(ncells) first, so the runner sets t_i_length = ncells.
#pragma once

namespace lfric::physics::theta_field_sizes {

inline int t_i_length = 1, t_j_length = 1;

}  // namespace lfric::physics::theta_field_sizes
