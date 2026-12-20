// snowtherm (JULES jules/science/snow/snowtherm_mod.f90).
#include "jules/snowtherm_mod.hpp"

#include "support/fortran.hpp"
#include "jules/modules/jules_snow_mod.hpp"
#include "jules/host/water_constants_mod.hpp"

namespace lfric::physics {

void snowtherm(int land_pts, int surft_pts, V1<int> nsnow, V1<int> surft_index, V2<double> ds, V2<double> sice,
               V2<double> sliq, V2<double> csnow, V2<double> ksnow) {
  using namespace jules_snow_mod;
  using jules_host::water_constants_mod::hcapi;
  using jules_host::water_constants_mod::hcapw;
  using jules_host::water_constants_mod::rho_water;

  for (int n = 1; n <= nsmax; ++n)
    for (int l = 1; l <= land_pts; ++l) {
      csnow(l, n) = 0.0;
      ksnow(l, n) = 0.0;
    }

  for (int k = 1; k <= surft_pts; ++k) {
    const int l = surft_index(k);
    for (int n = 1; n <= nsnow(l); ++n) csnow(l, n) = sice(l, n) * hcapi + sliq(l, n) * hcapw;
    if (i_snow_cond_parm == ip_snow_cond_yen81) {
      for (int n = 1; n <= nsnow(l); ++n) {
        const double rho_snow = (sice(l, n) + sliq(l, n)) / ds(l, n);
        ksnow(l, n) = 2.22 * frpow(rho_snow / rho_water, 1.88);
      }
    } else if (i_snow_cond_parm == ip_snow_cond_calonne11) {
      for (int n = 1; n <= nsnow(l); ++n) {
        const double rho_snow = (sice(l, n) + sliq(l, n)) / ds(l, n);
        ksnow(l, n) = 0.024 - 1.23e-4 * rho_snow + 2.5e-6 * fipow(rho_snow, 2);
      }
    }
  }
}

}  // namespace lfric::physics
