// tilepts (JULES jules/control/shared/tilepts_jls.f90).
#include "physics/jules/tilepts_jls.hpp"

#include <algorithm>

#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/jules_surface_types_mod.hpp"

namespace lfric::physics {

void tilepts(int land_pts, V2<double> frac, V1<int> surft_pts, V2<int> surft_index, V1<bool> l_lice_point,
             V1<bool> l_lice_surft) {
  using jules_surface_mod::all_tiles;
  using jules_surface_mod::l_elev_land_ice;
  using jules_surface_types_mod::elev_ice;
  using jules_surface_types_mod::elev_rock;
  using jules_surface_types_mod::ice;
  using jules_surface_types_mod::ntype;

  for (int n = 1; n <= ntype; ++n) {
    int c = 0;
    l_lice_surft(n) = (n == ice || std::find(elev_ice.begin(), elev_ice.end(), n) != elev_ice.end());
    for (int l = 1; l <= land_pts; ++l) {
      surft_index(l, n) = 0;
      bool use_tile;
      if (all_tiles == 0) {
        use_tile = (frac(l, n) > 0.0);
        if (l_elev_land_ice && l_lice_point(l) && l_lice_surft(n)) use_tile = true;
      } else {
        use_tile = true;
        const bool is_rock = std::find(elev_rock.begin(), elev_rock.end(), n) != elev_rock.end();
        if (!l_lice_point(l)) {
          if (l_lice_surft(n) || is_rock) use_tile = false;
        } else {
          if (!(l_lice_surft(n) || is_rock)) use_tile = false;
        }
      }
      if (use_tile) {
        c = c + 1;
        surft_index(c, n) = l;
      }
    }
    surft_pts(n) = c;
  }
}

}  // namespace lfric::physics
