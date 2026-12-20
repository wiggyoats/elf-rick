// Port of casim/distributions.f90 (module distributions).
// Module arrays: dist_lambda(nz,nspecies), dist_mu, dist_n0 (A2, bounds 1..nz, 1..nspecies), dist_lams
// (A3, 1..nz, 1..nspecies, 1..2); m1, m2, m3, m3_old (private in the Fortran) are A1 1..nz.
// query_distributions: qfields(:,:) and cffields(:,:) are assumed-shape dummies: views with lower bounds 1.
#pragma once

#include "physics/casim/casim_common.hpp"
#include "physics/casim/mphys_parameters.hpp"

namespace lfric::physics::casim {

namespace distributions {
inline A2<double> dist_lambda, dist_mu, dist_n0;
inline A3<double> dist_lams;
inline A1<double> m1, m2, m3, m3_old;  // private in the Fortran
}  // namespace distributions

void initialise_distributions(int nz, int nspecies);
void query_distributions(int ixy_inner, mphys_parameters::hydro_params& params, V2<double> qfields,
                         V2<double> cffields);

}  // namespace lfric::physics::casim
