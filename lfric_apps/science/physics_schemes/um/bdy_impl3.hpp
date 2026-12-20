// bdy_impl3 (UM boundary_layer/bdy_impl3.f90): implicit solver for T and Q, first part.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// n = tdims%i_end - tdims%i_start + 1 (= pdims, i_start = 1). q, qcl, qcf and
// r_theta_levels have lower bound 0 in the second index (tdims_l%k_start).
void bdy_impl3(int n, int bl_levels, bool l_correct, V2<double> q, V2<double> qcl, V2<double> qcf,
               V2<double> q_latest, V2<double> qcl_latest, V2<double> qcf_latest, V2<double> t, V2<double> t_latest,
               V2<double> dtrdz_charney_grid, V2<double> rhokh, V2<double> rdz_charney_grid, V1<double> gamma1,
               V1<double> gamma2, V1<double> gamma_in, V2<double> r_theta_levels, V2<double> r_rho_levels,
               V1<int> k_blend_tq, V2<double> fqw, V2<double> ftl, V2<double> dqw, V2<double> dtl,
               V2<double> dqw_nt, V2<double> dtl_nt, V2<double> qw, V2<double> tl, V2<double> ct_ctq,
               V1<double> dqw1_1, V1<double> dtl1_1, V1<double> ctctq1_1);

}  // namespace lfric::physics
