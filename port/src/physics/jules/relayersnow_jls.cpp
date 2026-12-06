// relayersnow (JULES jules/science/snow/relayersnow_mod.f90).
#include "physics/jules/relayersnow_jls.hpp"

#include <stdexcept>

#include "physics/jules/layersnow_jls.hpp"
#include "physics/jules/modules/jules_albedo_mod.hpp"
#include "physics/jules/modules/jules_snow_mod.hpp"
#include "physics/um/modules/water_constants_mod.hpp"

namespace lfric::physics {

void relayersnow(int land_pts, int surft_pts, V1<int> surft_index, V1<double> rgrain0, V1<double> rho0,
                 V1<double> sice0, V1<double> snowfall, V1<double> snowmass, V1<double> tsnow0, V1<int> nsnow,
                 V2<double> ds, V1<double> rgrain, V2<double> rgrainl, V2<double> sice, V1<double> rho_snow_grnd,
                 V2<double> sliq, V2<double> tsnow, V2<double> rho_snow, V1<double> snowdepth) {
  using jules_radiation_mod::l_embedded_snow;
  using jules_radiation_mod::l_snow_albedo;
  using jules_snow_mod::i_relayer_opt;
  using jules_snow_mod::ip_relayer_linear;
  using jules_snow_mod::ip_relayer_rgrain_inv;
  using jules_snow_mod::l_rho_snow_corr;
  using jules_snow_mod::nsmax;
  using jules_snow_mod::r0;
  using jules_snow_mod::rho_snow_fresh;
  using water_constants_mod::hcapi;
  using water_constants_mod::hcapw;
  using water_constants_mod::tm;
  constexpr double thin_snow_limit = 1.0e-6;

  if (i_relayer_opt != ip_relayer_linear && i_relayer_opt != ip_relayer_rgrain_inv)
    throw std::runtime_error("relayersnow: Unrecognised option for relayering the snowpack (relayersnow_mod.f90:393)");

  if (!(l_snow_albedo || l_embedded_snow)) {
    for (int i = 1; i <= land_pts; ++i) rgrain(i) = r0;
    for (int n = 1; n <= nsmax; ++n)
      for (int i = 1; i <= land_pts; ++i) rgrainl(i, n) = r0;
  }

  for (int i = 1; i <= land_pts; ++i) snowdepth(i) = 0.0;
  for (int n = 1; n <= nsmax; ++n)
    for (int i = 1; i <= land_pts; ++i) rho_snow(i, n) = 0.0;

  A2<double> d0(1, land_pts, 0, nsmax);
  A1<int> nold(1, land_pts);
  A1<double> e(0, nsmax), newremains(1, nsmax), r(0, nsmax), s(0, nsmax), w(0, nsmax), u(1, nsmax);

  for (int i = 1; i <= land_pts; ++i) {
    d0(i, 0) = 0.0;
    nold(i) = nsnow(i);
  }
  for (int k = 1; k <= surft_pts; ++k) {
    const int i = surft_index(k);
    if (sice0(i) > 0.0) d0(i, 0) = sice0(i) / rho0(i);
    for (int n = 1; n <= nsnow(i); ++n) d0(i, n) = ds(i, n);
  }
  for (int k = 1; k <= surft_pts; ++k) {
    const int i = surft_index(k);
    snowdepth(i) = d0(i, 0);
    for (int n = 1; n <= nsnow(i); ++n) snowdepth(i) = snowdepth(i) + d0(i, n);
  }

  layersnow(land_pts, surft_pts, surft_index, snowdepth, nsnow, ds);

  for (int k = 1; k <= surft_pts; ++k) {
    const int i = surft_index(k);

    if (nsnow(i) > 0) {
      double csnow = sice0(i) * hcapi;
      e(0) = csnow * (tsnow0(i) - tm);
      r(0) = rgrain0(i);
      if (nold(i) == 0) {
        if (i_relayer_opt == ip_relayer_linear) {
          r(0) = (1.0 - snowfall(i) / snowmass(i)) * rgrain(i) + snowfall(i) / snowmass(i) * rgrain0(i);
        } else {
          r(0) = 1.0 / ((1.0 - snowfall(i) / snowmass(i)) / rgrain(i) + (snowfall(i) / snowmass(i)) / rgrain0(i));
        }
      }
      s(0) = sice0(i);
      w(0) = 0.0;
      for (int n = 1; n <= nold(i); ++n) {
        csnow = sice(i, n) * hcapi + sliq(i, n) * hcapw;
        e(n) = csnow * (tsnow(i, n) - tm);
        r(n) = rgrainl(i, n);
        s(n) = sice(i, n);
        w(n) = sliq(i, n);
      }

      for (int n = 1; n <= nsmax; ++n) {
        u(n) = 0.0;
        sice(i, n) = 0.0;
        sliq(i, n) = 0.0;
        rgrainl(i, n) = 0.0;
      }

      for (int n = 1; n <= nsnow(i); ++n) newremains(n) = ds(i, n);

      int iznew = 1;
      for (int old = 0; old <= nold(i); ++old) {
        double oldremains = d0(i, old);
        int izz = iznew;
        const int izz_start = izz;
        for (int nw = izz_start; nw <= nsnow(i); ++nw) {
          if (oldremains > newremains(nw)) {
            oldremains = oldremains - newremains(nw);
            if (d0(i, old) > thin_snow_limit) {
              const double wt = newremains(nw) / d0(i, old);
              u(nw) = u(nw) + e(old) * wt;
              sice(i, nw) = sice(i, nw) + s(old) * wt;
              sliq(i, nw) = sliq(i, nw) + w(old) * wt;
              if (i_relayer_opt == ip_relayer_linear) {
                rgrainl(i, nw) = rgrainl(i, nw) + r(old) * newremains(nw);
              } else {
                rgrainl(i, nw) = rgrainl(i, nw) + newremains(nw) / r(old);
              }
            }
            izz = nw + 1;
          } else {
            newremains(nw) = newremains(nw) - oldremains;
            if (d0(i, old) > thin_snow_limit) {
              const double wt = oldremains / d0(i, old);
              u(nw) = u(nw) + e(old) * wt;
              sice(i, nw) = sice(i, nw) + s(old) * wt;
              sliq(i, nw) = sliq(i, nw) + w(old) * wt;
              if (i_relayer_opt == ip_relayer_linear) {
                rgrainl(i, nw) = rgrainl(i, nw) + r(old) * oldremains;
              } else {
                rgrainl(i, nw) = rgrainl(i, nw) + oldremains / r(old);
              }
            }
            break;
          }
        }
        iznew = izz;
      }

      for (int n = 1; n <= nsnow(i); ++n) {
        csnow = sice(i, n) * hcapi + sliq(i, n) * hcapw;
        tsnow(i, n) = tm + u(n) / csnow;
        rho_snow(i, n) = (sice(i, n) + sliq(i, n)) / ds(i, n);
        if (i_relayer_opt == ip_relayer_linear) {
          rgrainl(i, n) = rgrainl(i, n) / ds(i, n);
        } else {
          rgrainl(i, n) = ds(i, n) / rgrainl(i, n);
        }
      }

      rgrain(i) = rgrainl(i, 1);
      rho_snow_grnd(i) = snowmass(i) / snowdepth(i);
    } else {
      if (snowmass(i) < 1.0e-9) {
        rho_snow_grnd(i) = rho_snow_fresh;
      } else if (l_rho_snow_corr) {
        rho_snow_grnd(i) = snowmass(i) / snowdepth(i);
      }
    }

    if (nsnow(i) < nsmax) {
      for (int n = nsnow(i) + 1; n <= nsmax; ++n) {
        rgrainl(i, n) = r0;
        rho_snow(i, n) = 0.0;
        sice(i, n) = 0.0;
        sliq(i, n) = 0.0;
        tsnow(i, n) = tm;
      }
    }
  }
}

}  // namespace lfric::physics
