// cv_parcel_neutral_dil (UM convection/cv_parcel_neutral_dil.f90): level of neutral buoyancy, CAPE, CIN.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// Only the undilute diagnosis (l_dilute false) is ported.
void cv_parcel_neutral_dil(int nunstable, V1<int> nlcl_c, V1<int> k_plume, bool l_dilute, V1<double> z_lcl_c,
                           V1<double> thv_pert, V2<double> z_full_c, V2<double> z_half_c,
                           V2<double> exner_theta_levels_c, V2<double> buoyancy, V2<double> buoyancy_dil,
                           V2<double> t_dens_env, V2<double> dqsatdz, V1<double> zh_c, V1<int> k_max,
                           V1<int> k_max_dil, V1<int> k_neutral, V1<int> k_neutral_dil, V1<double> max_buoy,
                           V1<double> max_buoy_dil, V1<double> ql_ad_c, V1<double> delthvu_c, V1<double> cape_c,
                           V1<double> cin_c);

}  // namespace lfric::physics
