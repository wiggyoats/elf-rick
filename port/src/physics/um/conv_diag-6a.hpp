// conv_diag_6a (UM convection/conv_diag-6a.f90): convective diagnosis driver.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// Only the l_extra_call = false, l_jules_flux = true path is ported. Arrays are
// (row_length, rows[, levels]) with row_length = n, rows = 1; logicals are int 0/1.
void conv_diag_6a(int n, int bl_levels, V3<double> p, V3<double> P_theta_lev, V3<double> exner_rho,
                  V3<double> rho_theta, V3<double> z_full, V3<double> z_half, V3<double> r_theta_levels,
                  V3<double> qcf, V3<double> qcl, V3<double> cloud_fraction, V2<double> pstar, V3<double> q,
                  V3<double> theta, V3<double> exner_theta_levels, V1<double> frac_land, V3<double> w_copy,
                  V1<double> fb_surf, V1<double> ustar, V1<double> zh, V1<double> zhpar, V1<double> dzh,
                  V1<double> qcl_inv_top, V1<double> z_lcl, V1<double> z_lcl_uv, V1<double> delthvu, V1<double> ql_ad,
                  V1<int> ntml, V1<int> ntpar, V1<int> nlcl, V1<int> cumulus, V1<int> l_shallow,
                  V1<int> l_congestus, V1<int> l_congestus2, V1<int> conv_type, V1<double> cin, V1<double> cape,
                  V1<double> entrain_coef, V1<double> qsat_lcl);

}  // namespace lfric::physics
