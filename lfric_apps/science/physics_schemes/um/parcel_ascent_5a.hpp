// parcel_ascent (UM convection/parcel_ascent_5a.f90): undilute parcel ascent.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// Only the undilute ascent (l_dilute false) and plume_water_load = 0 are ported.
void parcel_ascent(int npnts, int model_levels, V1<int> nlcl, V1<int> k_plume, bool l_dilute, V1<double> sl_plume,
                   V1<double> qw_plume, V2<double> t, V2<double> tl, V2<double> qcl, V2<double> qcf, V2<double> qw,
                   V2<double> t_dens_env, V2<double> p_theta_lev, V2<double> exner_theta_levels, V2<double> z_theta,
                   V2<double> entrain_fraction, V2<double> T_parc, V2<double> t_parc_dil, V2<double> ql_parc,
                   V2<double> buoyancy, V2<double> buoyancy_dil, V2<double> env_svl, V2<double> par_svl,
                   V2<double> par_svl_dil, V2<double> denv_bydz, V2<double> dpar_bydz, V2<double> dqsatdz);

}  // namespace lfric::physics
