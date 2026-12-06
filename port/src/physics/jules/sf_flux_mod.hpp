// sf_flux (JULES jules/science/surface/sf_flux_mod.f90): surface fluxes and the change in surface
// temperature (sea, sea ice and land tiles). Not ported: l_vegdrag (throws). The Fortran arguments
// nsnow, n, l_soil_point, scaling_urban and zdt are never used by the routine's active code and are
// omitted; fracs (fracaero_s) is only read when i_fix_neg_snow is v1-v3, so sea callers may omit it.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void sf_flux(int points, int surft_pts, V1<int> pts_index, V1<int> surft_index, V1<double> canhc,
             V1<double> dzsurf, V1<double> hcons, V1<double> ashtf, V1<double> qstar, V1<double> q_elev,
             V1<double> radnet, V1<double> resft, V1<double> rhokh_1, V1<double> snowdepth, double timestep,
             V1<double> t_elev, V1<double> ts1_elev, V1<double> tstar, V1<double> vfrac, V1<double> rhokh_can,
             V1<double> z0h, V1<double> z0m_eff, V2<double> z1_tq, double lh0, V1<double> emis_surft,
             V1<double> emis_soil, double salinityfactor, V1<double> anthrop_heat, bool l_vegdrag,
             V1<double> alpha1, V1<double> ashtf_prime, V1<double> fqw_1, V1<double> epot, V1<double> ftl_1,
             V1<double> dtstar, double sea_point, V1<double> fracs = {});

}  // namespace lfric::physics
