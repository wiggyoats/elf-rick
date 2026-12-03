// jules_land_sf_explicit (JULES jules/science/surface/jules_land_sf_explicit_jls.f90): explicit surface
// fluxes over land. Only the case without land points (land_pts = 0) is ported: everything that
// runs for an all-sea domain is the initialisation of the land-mean fields and of the neutral
// 10 m diagnostics.
#pragma once

#include "physics/jules/sf_diags_mod.hpp"
#include "physics/um/farray.hpp"

namespace lfric::physics {

// Returns l_cdr10m_snow.
bool jules_land_sf_explicit(int land_pts, strnewsfdiag& sf_diag, V2<double> rhokm_land, V2<double> cd_land,
                            V2<double> ch_land);

}  // namespace lfric::physics
