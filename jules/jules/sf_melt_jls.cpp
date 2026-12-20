// sf_melt (JULES jules/science/surface/sf_melt_jls.f90).
#include "jules/sf_melt_jls.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "support/fortran.hpp"
#include "jules/modules/jules_science_fixes_mod.hpp"
#include "jules/modules/jules_snow_mod.hpp"
#include "jules/modules/theta_field_sizes_mod.hpp"
#include "jules/host/planet_constants_mod.hpp"
#include "jules/host/water_constants_mod.hpp"

namespace lfric::physics {

void sf_melt(int points, V1<int> pts_index, V1<int> surft_index, int surft_pts, V2<double> fld_sea,
             V1<double> alpha1, V1<double> ashtf_prime, V2<double> dtrdz_1, V1<double> fracs, V1<double> resft,
             V1<double> rhokh_1, V1<double> tile_frac, double timestep, double r_gamma, V1<double> ei_surft,
             V2<double> fqw_1, V2<double> ftl_1, V1<double> fqw_surft, V1<double> ftl_surft,
             V1<double> tstar_surft, V1<double> snow_surft, V1<double> snowdepth, V1<double> melt_surft,
             V1<double> snowinc_surft) {
  using jules_host::planet_constants_mod::cp;
  using jules_host::water_constants_mod::lc;
  using jules_host::water_constants_mod::lf;
  using jules_host::water_constants_mod::rho_water;
  using jules_host::water_constants_mod::tm;
  (void)fracs;
  const int t_i_length = theta_field_sizes::t_i_length;
  if (jules_science_fixes_mod::i_fix_neg_snow != jules_science_fixes_mod::ip_fix_neg_snow_none)
    throw std::runtime_error("sf_melt: i_fix_neg_snow /= none not ported");
  const double rho_snow_const = jules_snow_mod::rho_snow_const;
  const double maskd = jules_snow_mod::maskd;
  const bool l_snowdep_surf = jules_snow_mod::l_snowdep_surf;
  const int frac_snow_subl_melt = jules_snow_mod::frac_snow_subl_melt;
  const bool l_fix_snow_frac = jules_science_fixes_mod::l_fix_snow_frac;

  for (int l = 1; l <= points; ++l) melt_surft(l) = 0.0;
  for (int k = 1; k <= surft_pts; ++k) {
    const int l = surft_index(k);
    const int j = (pts_index(l) - 1) / t_i_length + 1;
    const int i = pts_index(l) - (j - 1) * t_i_length;
    double snow_density;
    if (snowdepth(l) > std::sqrt(std::numeric_limits<double>::min())) {
      snow_density = snow_surft(l) / snowdepth(l);
    } else {
      snow_density = rho_snow_const;
    }
    if (l_snowdep_surf) {
      snow_density = fmax2(rho_snow_const, snow_density);
      snow_density = fmin2(rho_water, snow_density);
    } else {
      snow_density = fmax2(1.0, snow_density);
      snow_density = fmin2(1000.0, snow_density);
    }
    // i_fix_neg_snow == none
    snowinc_surft(l) = -fmin2(snow_surft(l), ei_surft(l) * timestep);
    const double snow_new = fmax2(0.0, snow_surft(l) + snowinc_surft(l));
    const double rhokh1_prime = 1.0 / (1.0 / rhokh_1(l) + r_gamma * dtrdz_1(i, j));
    if (snow_new > 0.0 && tstar_surft(l) > tm) {
      const double lcmelt = (cp + lc * alpha1(l) * resft(l)) * rhokh1_prime + ashtf_prime(l);
      const double lsmelt = lcmelt + lf * alpha1(l) * rhokh1_prime;
      if (frac_snow_subl_melt == 1) {
        if (l_fix_snow_frac && snow_new / snow_density <= std::sqrt(2.0 * std::numeric_limits<double>::epsilon()) / maskd) {
          snowinc_surft(l) = -fmin2(snow_surft(l), (lcmelt * (tstar_surft(l) - tm) * maskd * snow_new / snow_density / lf +
                                                    ei_surft(l)) * timestep);
        } else {
          snowinc_surft(l) = -fmin2(snow_surft(l), (lcmelt * (tstar_surft(l) - tm) *
                                                        (1.0 - std::exp(-maskd * snow_new / snow_density)) / lf +
                                                    ei_surft(l)) * timestep);
        }
      } else {
        snowinc_surft(l) = -fmin2(snow_surft(l), (lcmelt * (tstar_surft(l) - tm) / lf + ei_surft(l)) * timestep);
      }
      melt_surft(l) = -snowinc_surft(l) / timestep - ei_surft(l);
      const double dtstar = -lf * melt_surft(l) / lsmelt;
      tstar_surft(l) = tstar_surft(l) + dtstar;
      double dftl = cp * rhokh1_prime * dtstar;
      double dfqw = alpha1(l) * resft(l) * rhokh1_prime * dtstar;
      ftl_surft(l) = ftl_surft(l) + dftl;
      fqw_surft(l) = fqw_surft(l) + dfqw;
      ei_surft(l) = ei_surft(l) + dfqw;
      dftl = tile_frac(l) * dftl;
      dfqw = tile_frac(l) * dfqw;
      ftl_1(i, j) = ftl_1(i, j) + fld_sea(i, j) * dftl;
      fqw_1(i, j) = fqw_1(i, j) + fld_sea(i, j) * dfqw;
    }
  }
}

}  // namespace lfric::physics
