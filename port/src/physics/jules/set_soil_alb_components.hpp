// set_soil_alb_components_mod (JULES)
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// albsoil(land_pts), cosz_gb(land_pts) -> albudir(land_pts,2), albudif(land_pts,2); albobs_scaling is optional
void set_soil_alb_components(int land_pts, V1<double> albsoil, V1<double> cosz_gb, V2<double> albudir,
                             V2<double> albudif);

}  // namespace lfric::physics
