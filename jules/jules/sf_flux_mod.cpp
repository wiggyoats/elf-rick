// sf_flux (JULES jules/science/surface/sf_flux_mod.f90).
#include "jules/sf_flux_mod.hpp"

#include <stdexcept>

#include "support/fortran.hpp"
#include "jules/modules/csigma_mod.hpp"
#include "jules/modules/jules_science_fixes_mod.hpp"
#include "jules/modules/jules_surface_mod.hpp"
#include "jules/modules/theta_field_sizes_mod.hpp"
#include "jules/host/planet_constants_mod.hpp"
#include "jules/host/water_constants_mod.hpp"

namespace lfric::physics {

void sf_flux(int points, int surft_pts, V1<int> pts_index, V1<int> surft_index, V1<double> canhc,
             V1<double> dzsurf, V1<double> hcons, V1<double> ashtf, V1<double> qstar, V1<double> q_elev,
             V1<double> radnet, V1<double> resft, V1<double> rhokh_1, V1<double> snowdepth, double timestep,
             V1<double> t_elev, V1<double> ts1_elev, V1<double> tstar, V1<double> vfrac, V1<double> rhokh_can,
             V1<double> z0h, V1<double> z0m_eff, V2<double> z1_tq, double lh0, V1<double> emis_surft,
             V1<double> emis_soil, double salinityfactor, V1<double> anthrop_heat, bool l_vegdrag,
             V1<double> alpha1, V1<double> ashtf_prime, V1<double> fqw_1, V1<double> epot, V1<double> ftl_1,
             V1<double> dtstar, double sea_point, V1<double> fracs) {
  using csigma::sbcon;
  using jules_host::planet_constants_mod::cp;
  using jules_host::planet_constants_mod::grcp;
  using jules_host::planet_constants_mod::ls;
  const int t_i_length = theta_field_sizes::t_i_length;
  // l_vegcan_soilfx is .true. (jules_physics_init_mod); l_aggregate is .false.
  if (l_vegdrag) throw std::runtime_error("sf_flux: l_vegdrag not ported");
  using namespace jules_science_fixes_mod;
  using jules_host::water_constants_mod::lc;
  using jules_host::water_constants_mod::lf;
  constexpr bool l_vegcan_soilfx = true;  // jules_physics_init_mod

  for (int l = 1; l <= points; ++l) {
    ftl_1(l) = 0.0;
    epot(l) = 0.0;
  }
  double lambda = 1.0;
  for (int k = 1; k <= surft_pts; ++k) {
    const int l = surft_index(k);
    const int j = (pts_index(l) - 1) / t_i_length + 1;
    const int i = pts_index(l) - (j - 1) * t_i_length;
    // l_vegcan_soilfx
    if (l_vegcan_soilfx)
    lambda = 2.0 * hcons(l) / dzsurf(l) /
             (2.0 * hcons(l) / dzsurf(l) + rhokh_can(l) + 4.0 * emis_soil(l) * emis_surft(l) * sbcon * fipow(tstar(l), 3));
    double lh = lh0;
    if (i_fix_neg_snow == ip_fix_neg_snow_none || i_fix_neg_snow == ip_fix_neg_snow_none_corr) {
      if (snowdepth(l) > 0.0) lh = ls;
    } else {  // ip_fix_neg_snow_v1, v2, v3: effective latent heat; resft should not be 0 if there is any snow
      if (resft(l) > 0.0) lh = lc + lf * fracs(l) / resft(l);
    }
    ftl_1(l) = rhokh_1(l) * (tstar(l) - t_elev(l) - grcp * (z1_tq(i, j) + z0m_eff(l) - z0h(l)));
    epot(l) = rhokh_1(l) * (salinityfactor * qstar(l) - q_elev(l));
    fqw_1(l) = resft(l) * epot(l);
    const double surf_ht_flux = ((1.0 - vfrac(l)) * ashtf(l) + vfrac(l) * rhokh_can(l) * lambda) * (tstar(l) - ts1_elev(l)) +
                                vfrac(l) * emis_soil(l) * emis_surft(l) * sbcon * lambda *
                                    (frpow(tstar(l), 4.0) - frpow(ts1_elev(l), 4.0));
    ashtf_prime(l) = 4.0 * (1.0 + lambda * emis_soil(l) * vfrac(l)) * emis_surft(l) * sbcon * frpow(tstar(l), 3.0) +
                     lambda * vfrac(l) * rhokh_can(l) + (1.0 - vfrac(l)) * ashtf(l) + canhc(l) / timestep;
    dtstar(l) = (radnet(l) + anthrop_heat(l) - cp * ftl_1(l) - lh * fqw_1(l) - surf_ht_flux) /
                (rhokh_1(l) * (cp + lh * alpha1(l) * resft(l)) + ashtf_prime(l));
    ftl_1(l) = ftl_1(l) + rhokh_1(l) * dtstar(l) * (1.0 - sea_point);
    fqw_1(l) = fqw_1(l) + resft(l) * rhokh_1(l) * alpha1(l) * dtstar(l) * (1.0 - sea_point);
    if (jules_surface_mod::l_epot_corr) {
      const double dtstar_pot = (radnet(l) + anthrop_heat(l) - cp * ftl_1(l) - lh * epot(l) - surf_ht_flux) /
                                (rhokh_1(l) * (cp + lh * alpha1(l)) + ashtf_prime(l));
      epot(l) = epot(l) + rhokh_1(l) * alpha1(l) * dtstar_pot;
    } else {
      epot(l) = epot(l) + rhokh_1(l) * alpha1(l) * dtstar(l);
    }
  }
}

}  // namespace lfric::physics
