// Port of casim/passive_fields.f90 (module passive_fields): fields not updated during the microphysics.
// Module arrays (all 1-based): rho, pressure, exner, rexner, dz, w, rdz_on_rho, qws, qws0, tdegk (TdegK),
// tdegc (TdegC): A2 (1..nz, 1..nxy_inner); z, tke (1..nz), rhcrit_1d (never allocated), min_dz (1..nxy_inner).
// The private scalars dt, nz, kl, ku are also declared here.
#pragma once

#include "physics/casim/casim_common.hpp"

namespace lfric::physics::casim {

namespace passive_fields {
inline A2<double> rho, pressure, exner, rexner, dz, qws, qws0, tdegc, tdegk, w, rdz_on_rho;
inline A1<double> z, tke, rhcrit_1d, min_dz;
inline double dt = 0.0;
inline int kl = 0, ku = 0, nz = 0;
}  // namespace passive_fields

void initialise_passive_fields(int kl_arg, int ku_arg);

// The rank-3 input dummies are assumed-shape (:,:,:): views with lower bounds 1 in every dimension (the
// index ix, jy used below are Fortran positions in them); qfields is (nz, nq, nxy_inner).
void set_passive_fields(int nxy_inner_loop, int ixy_outer, int is_in, int js_in, int je_in, double dt_in,
                        V3<double> rho_in, V3<double> p_in, V3<double> exner_in, V3<double> dz_in,
                        V3<double> w_in, V3<double> tke_in, V3<double> qfields);

}  // namespace lfric::physics::casim
