// bdy_impl4 (UM boundary_layer/bdy_impl4.f90): implicit solver for T and Q, back substitution.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// n = tdims%i_end - tdims%i_start + 1 (= pdims, i_start = 1). r_rho_levels is (n, 1:bl_levels).
// l_ftl and l_fqw are BL_diag%l_ftl and BL_diag%l_fqw.
void bdy_impl4(int n, int bl_levels, bool l_correct, V1<double> gamma1, V1<double> gamma2,
               V2<double> rdz_charney_grid, V2<double> r_rho_levels, V2<double> dtrdz_charney_grid,
               V2<double> ct_ctq, V2<double> dqw_nt, V2<double> dtl_nt, V2<double> qw, V2<double> tl,
               V2<double> fqw, V2<double> ftl, V2<double> fqw_star, V2<double> ftl_star, V2<double> dqw,
               V2<double> dtl, V2<double> rhokh, bool l_ftl, bool l_fqw, V2<double> t_latest, V2<double> q_latest);

}  // namespace lfric::physics
