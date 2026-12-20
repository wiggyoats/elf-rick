// pc2_bl_inhom_ice (UM large_scale_cloud/pc2_bl_inhom_ice.f90): inhomogeneous forcing of ice by the BL.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// Arrays are (n, nlayers) (tdims i = 1..n, j = 1, k = 1..nlayers).
void pc2_bl_inhom_ice(int n, int nlayers, V2<double> qcf_latest, V2<double> qcf_earliest, V2<double> cff_earliest,
                      V2<double> cff_latest, V2<double> cf_latest);

}  // namespace lfric::physics
