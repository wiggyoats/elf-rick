// snowgrain (JULES jules/science/snow/snowgrain_mod.f90).
#include "jules/snowgrain_jls.hpp"

#include <cmath>

#include "support/fortran.hpp"
#include "jules/modules/c_rmol_mod.hpp"
#include "jules/modules/jules_snow_mod.hpp"
#include "jules/host/conversions_mod.hpp"
#include "jules/host/water_constants_mod.hpp"

namespace lfric::physics {

void snowgrain(int land_pts, int surft_pts, double timestep, V1<int> nsnow, V1<int> surft_index, V2<double> sice,
               V1<double> snowfall, V1<double> snowmass, V2<double> tsnow, V1<double> tstar_surft, V1<double> rgrain,
               V2<double> rgrainl, V1<double> rgrain0) {
  (void)land_pts;
  using c_rmol::rmol;
  using jules_host::conversions_mod::pi;
  using jules_host::conversions_mod::rsec_per_hour;
  using jules_snow_mod::i_grain_growth_opt;
  using jules_snow_mod::ip_grain_growth_marshall89;
  using jules_snow_mod::ip_grain_growth_taillandier_et;
  using jules_snow_mod::nsmax;
  using jules_snow_mod::r0;
  using jules_snow_mod::rmax;
  using jules_snow_mod::snow_ggr;
  using jules_host::water_constants_mod::rho_ice;
  using jules_host::water_constants_mod::tm;

  for (int k = 1; k <= surft_pts; ++k) {
    const int i = surft_index(k);
    rgrain0(i) = r0;

    if (nsnow(i) == 0) {
      if (snowmass(i) > 0.0) {
        double rate = snow_ggr[0];
        if (tstar_surft(i) < tm) {
          if (i_grain_growth_opt == ip_grain_growth_marshall89) {
            if (rgrain(i) < 150.0) {
              rate = snow_ggr[1];
            } else {
              rate = snow_ggr[2] * std::exp(-3.7e4 / (rmol * tstar_surft(i)));
            }
          } else if (i_grain_growth_opt == ip_grain_growth_taillandier_et) {
            const double ssa = 3.0 / (rho_ice * 1.0e-6 * rgrain(i));
            const double ssa_0 = 3.0 / (rho_ice * 1.0e-6 * r0);
            const double agrain_et = 0.00760 * ssa_0 - 0.176 * (tstar_surft(i) - tm - 2.96);
            const double bgrain_et = 0.0629 * ssa_0 - 1.50 * (tstar_surft(i) - tm - 11.2);
            rate = (1.0e-6 / rsec_per_hour) * rho_ice * (2.0 * pi * agrain_et / 3.0) * fipow(rgrain(i), 3) *
                   std::exp((ssa - bgrain_et) / agrain_et);
          }
        }
        rgrain(i) = std::sqrt(fipow(rgrain(i), 2) + (rate / pi) * timestep) - (rgrain(i) - r0) * snowfall(i) / 2.5;
        rgrain(i) = fmin2(rmax, rgrain(i));
        rgrain(i) = fmax2(r0, rgrain(i));
      } else {
        rgrain(i) = r0;
      }
    } else {
      for (int n = 1; n <= nsnow(i); ++n) {
        if (sice(i, n) > 0) {
          double rate = snow_ggr[0];
          if (tsnow(i, n) < tm) {
            if (i_grain_growth_opt == ip_grain_growth_marshall89) {
              if (rgrainl(i, n) < 150.0) {
                rate = snow_ggr[1];
              } else {
                rate = snow_ggr[2] * std::exp(-3.7e4 / (rmol * tsnow(i, n)));
              }
            } else if (i_grain_growth_opt == ip_grain_growth_taillandier_et) {
              const double ssa = 3.0 / (rho_ice * 1.0e-6 * rgrainl(i, n));
              const double ssa_0 = 3.0 / (rho_ice * 1.0e-6 * r0);
              const double agrain_et = 0.00760 * ssa_0 - 0.176 * (tsnow(i, n) - tm - 2.96);
              const double bgrain_et = 0.0629 * ssa_0 - 1.50 * (tsnow(i, n) - tm - 11.2);
              rate = (1.0e-6 / rsec_per_hour) * rho_ice * (2.0 * pi * agrain_et / 3.0) * fipow(rgrainl(i, n), 3) *
                     std::exp((ssa - bgrain_et) / agrain_et);
            }
          }
          rgrainl(i, n) = std::sqrt(fipow(rgrainl(i, n), 2) + (rate / pi) * timestep);
          rgrainl(i, n) = fmin2(rmax, rgrainl(i, n));
          rgrainl(i, n) = fmax2(r0, rgrainl(i, n));
        }
      }
      if (nsnow(i) < nsmax)
        for (int n = nsnow(i) + 1; n <= nsmax; ++n) rgrainl(i, n) = rgrain0(i);
    }
  }
}

}  // namespace lfric::physics
