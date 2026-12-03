// jules_land_sf_implicit (JULES jules/science/surface/jules_land_sf_implicit.jls.f90): implicit
// land surface update. Ported for a domain with no land points: the land loops are empty, only the
// grid-box zeroing remains; land points throw.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void jules_land_sf_implicit(int land_pts, V2<double> ei_land, V2<double> surf_ht_flux_land);

}  // namespace lfric::physics
