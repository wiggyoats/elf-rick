// set_soil_alb_components_mod (JULES), ported from set_soil_alb_components.f90
#include "physics/jules/set_soil_alb_components.hpp"

#include <limits>

#include "physics/jules/calc_direct_albsoil_mod.hpp"
#include "physics/jules/modules/jules_radiation_mod.hpp"

namespace lfric::physics {

void set_soil_alb_components(int land_pts, V1<double> albsoil, V1<double> cosz_gb, V2<double> albudir,
                             V2<double> albudif, const double* albobs_scaling1, const double* albobs_scaling2) {
  using jules_radiation_mod::l_hapke_soil;
  using jules_radiation_mod::l_partition_albsoil;
  using jules_radiation_mod::ratio_albsoil;
  using jules_radiation_mod::swdn_frac_albsoil;
  const double eps = std::numeric_limits<double>::epsilon();
  if (l_partition_albsoil) {
    for (int l = 1; l <= land_pts; ++l) {
      if (albsoil(l) < 0.6) {
        albudif(l, 1) = albsoil(l) / (1.0 + swdn_frac_albsoil * (ratio_albsoil - 1.0));
        albudif(l, 2) = albsoil(l) * ratio_albsoil / (1.0 + swdn_frac_albsoil * (ratio_albsoil - 1.0));
      } else {
        albudif(l, 1) = albsoil(l);
        albudif(l, 2) = albsoil(l);
      }
    }
  } else {
    for (int l = 1; l <= land_pts; ++l) {
      albudif(l, 1) = albsoil(l);
      albudif(l, 2) = albsoil(l);
    }
  }
  if (albobs_scaling1) {
    for (int l = 1; l <= land_pts; ++l) {
      albudif(l, 1) = albudif(l, 1) * albobs_scaling1[l - 1];
      albudif(l, 2) = albudif(l, 2) * albobs_scaling2[l - 1];
    }
  }
  if (l_hapke_soil) {
    for (int l = 1; l <= land_pts; ++l) {
      if (cosz_gb(l) > eps) {
        albudir(l, 1) = calc_direct_albsoil(albudif(l, 1), cosz_gb(l));
        albudir(l, 2) = calc_direct_albsoil(albudif(l, 2), cosz_gb(l));
      } else {
        albudir(l, 1) = albudif(l, 1);
        albudir(l, 2) = albudif(l, 2);
      }
    }
  } else {
    for (int l = 1; l <= land_pts; ++l) {
      albudir(l, 1) = albudif(l, 1);
      albudir(l, 2) = albudif(l, 2);
    }
  }
}

}  // namespace lfric::physics
