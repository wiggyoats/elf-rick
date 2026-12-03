// pc2_delta_hom_turb (UM large_scale_cloud/pc2_delta_hom_turb.f90): PC2 homogeneous forcing and turbulence.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// Arrays are (n, nlayers) (tdims/pdims i = 1..n, j = 1, k = 1..nlayers).
void pc2_delta_hom_turb(int n, int nlayers, V2<double> p_theta_levels, V2<double> t, V2<double> q, V2<double> qcl,
                        V2<double> cf, V2<double> cfl, V2<double> cff, V2<double> dtin, V2<double> dqin,
                        V2<double> dtpc2, V2<double> dqpc2, V2<double> dqclpc2, V2<double> dcfpc2,
                        V2<double> dcflpc2, double dbsdtbs0, double dbsdtbs1, bool l_mixing_ratio);

}  // namespace lfric::physics
