// pc2_bl_forced_cu (UM large_scale_cloud/pc2_bl_forced_cu.f90): forced cumulus cloud at the top of the BL.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// Single-level fields are (n); 3-D fields are (n, nlayers) (tdims i = 1..n, j = 1).
void pc2_bl_forced_cu(int n, int nlayers, V1<double> zhnl, V1<double> dzh, V1<double> zlcl, V1<double> bl_type_3,
                      V1<double> bl_type_6, V2<double> z_theta, V1<double> qcl_inv_top, V2<double> cca0,
                      V2<double> ccw0, V1<int> ccb0, V1<int> cct0, V1<int> lcbase0, V2<double> cfl_latest,
                      V2<double> cf_latest, V2<double> qcl_latest, V2<double> q_latest, V2<double> t_latest,
                      bool l_wtrac_bl);

}  // namespace lfric::physics
