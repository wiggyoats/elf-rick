// conv_diag_comp_6a (UM convection/conv_diag_comp-6a.f90): convective diagnosis on the unstable points.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// Arrays (row_length, rows[, levels]) are V2/V3 with the Fortran bounds; the compressed
// per-unstable-point arrays are V1 over 1:nunstable.
void conv_diag_comp_6a(int row_length, int rows, int bl_levels, int nunstable, V1<int> index_i, V1<int> index_j,
                       V3<double> p, V3<double> P_theta_lev, V3<double> exner_rho, V3<double> rho_theta,
                       V3<double> z_full, V3<double> z_half, V3<double> r_theta_levels, V3<double> qcf, V3<double> qcl,
                       V3<double> cloud_fraction, V2<double> pstar, V3<double> q, V3<double> theta,
                       V3<double> exner_theta_levels, V1<double> frac_land, V3<double> w_copy, V1<double> tv1_sd,
                       V1<double> bl_vscale2, V2<int> ntml, V2<int> ntpar, V2<int> nlcl, V2<int> cumulus,
                       V2<int> l_shallow, V2<int> l_congestus, V2<int> l_congestus2, V2<int> conv_type, V2<double> zh,
                       V2<double> zhpar, V2<double> dzh, V2<double> qcl_inv_top, V2<double> z_lcl,
                       V2<double> z_lcl_uv, V2<double> delthvu, V2<double> ql_ad, V2<double> cin, V2<double> cape,
                       V2<double> entrain_coef, V2<double> qsat_lcl);

}  // namespace lfric::physics
