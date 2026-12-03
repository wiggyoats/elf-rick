// jules_land_sf_implicit (JULES jules/science/surface/jules_land_sf_implicit.jls.f90), no land points.
#include "physics/jules/jules_land_sf_implicit_jls.hpp"

#include <stdexcept>

#include "physics/jules/modules/theta_field_sizes_mod.hpp"

namespace lfric::physics {

void jules_land_sf_implicit(int land_pts, V2<double> ei_land, V2<double> surf_ht_flux_land) {
  const int ni = theta_field_sizes::t_i_length, nj = theta_field_sizes::t_j_length;
  if (land_pts > 0) throw std::runtime_error("jules_land_sf_implicit: land points not ported");
  // sf_evap and sf_melt only act on the land points: none
  for (int j = 1; j <= nj; ++j)
    for (int i = 1; i <= ni; ++i) {
      ei_land(i, j) = 0.0;
      // snowmelt(i,j) = 0.0 (only used for the snomlt_surf_htf diagnostic)
    }
  for (int j = 1; j <= nj; ++j)
    for (int i = 1; i <= ni; ++i) surf_ht_flux_land(i, j) = 0.0;
}

}  // namespace lfric::physics
