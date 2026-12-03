// lift_cond_lev (UM convection/lift_cond_lev_5a.f90): lifting condensation level.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void lift_cond_lev(int npnts, int nlev, V1<int> k_plume, V1<double> pstar, V2<double> q, V2<double> t,
                   V2<double> p_theta_lev, V2<double> exner_rho, V2<double> z_rho, V1<double> T_lcl, V1<double> p_lcl,
                   V1<double> z_lcl, V1<double> qsat_lcl);

}  // namespace lfric::physics
