// compactsnow (JULES jules/science/snow/compactsnow_mod.f90).
#include "jules/compactsnow_jls.hpp"

#include <cmath>
#include <limits>

#include "support/fortran.hpp"
#include "jules/modules/jules_snow_mod.hpp"
#include "jules/host/planet_constants_mod.hpp"
#include "jules/host/water_constants_mod.hpp"

namespace lfric::physics {

void compactsnow(int land_pts, int surft_pts, double timestep, V1<int> nsnow, V1<int> surft_index, V2<double> sice,
                 V2<double> sliq, V2<double> tsnow, V2<double> rho_snow, V2<double> ds) {
  (void)land_pts;
  using jules_snow_mod::a_snow_et;
  using jules_snow_mod::b_snow_et;
  using jules_snow_mod::c_snow_et;
  using jules_snow_mod::l_et_metamorph;
  using jules_snow_mod::nsmax;
  using jules_snow_mod::rho_snow_et_crit;
  using jules_host::planet_constants_mod::g;
  using jules_host::water_constants_mod::rho_ice;
  using jules_host::water_constants_mod::tm;
  const double eps = std::numeric_limits<double>::epsilon();

  for (int k = 1; k <= surft_pts; ++k) {
    const int l = surft_index(k);
    double mass = 0.0;
    for (int n = 1; n <= nsmax; ++n) ds(l, n) = 0.0;
    for (int n = 1; n <= nsnow(l); ++n) {
      mass = mass + 0.5 * (sice(l, n) + sliq(l, n));
      double rho = rho_snow(l, n);
      rho = rho + 0.5e-7 * rho * g * mass * timestep * std::exp(14.643 - 4.0e3 / tsnow(l, n) - 0.02 * rho);
      if (l_et_metamorph)
        rho = rho + rho * timestep * a_snow_et *
                        std::exp(-b_snow_et * (tm - tsnow(l, n)) - c_snow_et * fmax2(0.0, rho - rho_snow_et_crit));
      rho = fmin2(rho, rho_ice);
      if (rho > eps) ds(l, n) = (sice(l, n) + sliq(l, n)) / rho;
      rho_snow(l, n) = rho;
      mass = mass + 0.5 * (sice(l, n) + sliq(l, n));
    }
  }
}

}  // namespace lfric::physics
