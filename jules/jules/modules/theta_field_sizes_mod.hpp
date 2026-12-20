// Mirror of theta_field_sizes (UM): t_i_length, t_j_length (= row_length, rows). The jules_exp
// algorithm calls um_sizes_init(ncells) first, so the runner sets t_i_length = ncells.
#pragma once

namespace lfric::physics::theta_field_sizes {

// thread_local: the JULES column-set kernels (jules_exp, jules_imp, jules_extra) set these from their column count
// on entry and run in chunks of columns on several threads at once; every reader is in their call trees, on the
// thread that set them.
inline thread_local int t_i_length = 1, t_j_length = 1;

}  // namespace lfric::physics::theta_field_sizes
