// snowpack (JULES jules/science/snow/snowpack_mod.f90).
#include "jules/snowpack_jls.hpp"

#include <limits>
#include <stdexcept>

#include "support/fortran.hpp"
#include "jules/modules/jules_albedo_mod.hpp"
#include "jules/modules/jules_snow_mod.hpp"
#include "jules/modules/jules_soil_mod.hpp"
#include "jules/modules/jules_surface_mod.hpp"
#include "jules/tridag_jls.hpp"
#include "jules/host/water_constants_mod.hpp"

namespace lfric::physics {

void snowpack(int surft_n, int land_pts, int surft_pts, double timestep, bool cansnowtile, V1<int> nsnow,
              V1<int> surft_index, int nsurft, V2<double> csnow, V1<double> ei_surft, V1<double> hcaps1_soilt,
              V1<double> hcons, V1<double> infiltration, V2<double> ksnow, V1<double> rho_snow_grnd,
              V1<double> smcl1_soilt, V1<double> snowfall, V1<double> sthf1_soilt, V1<double> surf_htf_surft,
              V2<double> tile_frac, V1<double> smvcst1_soilt, V2<double> ds, V1<double> melt_surft,
              V1<double> snowinc_surft, V2<double> sice, V2<double> sliq, V1<double> snomlt_sub_htf,
              V1<double> snowdepth, V1<double> snowmass, V2<double> tsnow, V1<double> t_soil1_soilt,
              V1<double> tsurf_elev_surft, V1<double> snow_soil_htf, V2<double> rho_snow, V1<double> rho0,
              V1<double> sice0, V1<double> tsnow0, strnewsfdiag& sf_diag, V1<double> non_lake_frac,
              V1<bool> l_lice_point, V1<bool> l_lice_surft, V1<double> lake_h_ice_gb, V1<double> lake_h_mxl_gb,
              V1<double> lake_depth_gb) {
  (void)nsurft;
  (void)tsurf_elev_surft;
  (void)non_lake_frac;
  (void)l_lice_surft;
  (void)lake_h_ice_gb;
  (void)lake_h_mxl_gb;
  (void)lake_depth_gb;
  using jules_snow_mod::i_basal_melting_opt;
  using jules_snow_mod::ip_basal_melting_diag_0;
  using jules_snow_mod::l_snow_infilt;
  using jules_snow_mod::nsmax;
  using jules_snow_mod::rho_snow_fresh;
  using jules_snow_mod::snowliqcap;
  using jules_host::water_constants_mod::hcapi;
  using jules_host::water_constants_mod::hcapw;
  using jules_host::water_constants_mod::lf;
  using jules_host::water_constants_mod::rho_ice;
  using jules_host::water_constants_mod::rho_water;
  using jules_host::water_constants_mod::tm;
  constexpr double r_gamma = 0.5;
  const double eps = std::numeric_limits<double>::epsilon();

  if (jules_surface_mod::l_flake_model) throw std::runtime_error("snowpack: l_flake_model not ported");
  if (jules_surface_mod::l_elev_land_ice) throw std::runtime_error("snowpack: l_elev_land_ice not ported");
  if (sf_diag.l_snice) throw std::runtime_error("snowpack: sf_diag%l_snice not ported");

  A1<double> asnow(1, nsmax), a(1, nsmax), b(1, nsmax), c(1, nsmax), dt(1, nsmax), r(1, nsmax);

  for (int n = 1; n <= nsmax; ++n)
    for (int i = 1; i <= land_pts; ++i) rho_snow(i, n) = 0.0;
  for (int i = 1; i <= land_pts; ++i) snow_soil_htf(i) = 0.0;

  for (int k = 1; k <= surft_pts; ++k) {
    const int i = surft_index(k);

    double tsoilw = t_soil1_soilt(i);
    const double hconsw = hcons(i);
    const double dzsoilw = jules_soil_mod::dzsoil[0];

    double g_snow_surf = surf_htf_surft(i);
    if (!cansnowtile) g_snow_surf = g_snow_surf + lf * melt_surft(i);

    if (nsnow(i) == 0) {
      snowmass(i) = snowmass(i) + snowfall(i);

      if (!cansnowtile) {
        snowmass(i) = snowmass(i) + snowinc_surft(i);
      }

      if (!l_lice_point(i) && (cansnowtile || (i_basal_melting_opt == ip_basal_melting_diag_0))) {
        if (tsoilw > tm) {
          const double smclf = rho_water * dzsoilw * smvcst1_soilt(i) * sthf1_soilt(i);
          const double tile_frac_lake_adj = 0.0;
          const double asoil = 1.0 / (dzsoilw * hcaps1_soilt(i) + hcapw * (smcl1_soilt(i) - smclf) + hcapi * smclf);
          const double submelt = fmin2(snowmass(i) / timestep, (tsoilw - tm) / (lf * asoil * timestep));

          snowmass(i) = snowmass(i) - submelt * timestep;
          tsoilw = tsoilw - (tile_frac(i, surft_n) + tile_frac_lake_adj) * asoil * timestep * lf * submelt;
          melt_surft(i) = melt_surft(i) + submelt;
          snomlt_sub_htf(i) = snomlt_sub_htf(i) + tile_frac(i, surft_n) * lf * submelt;
        }
      }

      snow_soil_htf(i) = surf_htf_surft(i);
      snowdepth(i) = snowmass(i) / rho_snow_grnd(i);

      if (nsmax > 0) {
        rho0(i) = rho_snow_grnd(i);
        sice0(i) = snowmass(i);
        tsnow0(i) = fmin2(tsoilw, tm);
      }
    } else {
      double can_melt;
      if (cansnowtile) {
        can_melt = melt_surft(i);
      } else {
        can_melt = 0.0;
      }

      if (nsnow(i) == 1) {
        asnow(1) = 2.0 / (snowdepth(i) / ksnow(i, 1) + dzsoilw / hconsw);
        snow_soil_htf(i) = asnow(1) * (tsnow(i, 1) - tsoilw);
        dt(1) = (g_snow_surf - snow_soil_htf(i)) * timestep / (csnow(i, 1) + r_gamma * asnow(1) * timestep);
        snow_soil_htf(i) = asnow(1) * (tsnow(i, 1) + r_gamma * dt(1) - tsoilw);
        tsnow(i, 1) = tsnow(i, 1) + dt(1);
      } else {
        for (int n = 1; n <= nsnow(i) - 1; ++n)
          asnow(n) = 2.0 / (ds(i, n) / ksnow(i, n) + ds(i, n + 1) / ksnow(i, n + 1));
        int n = nsnow(i);
        asnow(n) = 2.0 / (ds(i, n) / ksnow(i, n) + dzsoilw / hconsw);
        a(1) = 0.0;
        b(1) = csnow(i, 1) + r_gamma * asnow(1) * timestep;
        c(1) = -r_gamma * asnow(1) * timestep;
        r(1) = (g_snow_surf - asnow(1) * (tsnow(i, 1) - tsnow(i, 2))) * timestep;
        for (n = 2; n <= nsnow(i) - 1; ++n) {
          a(n) = -r_gamma * asnow(n - 1) * timestep;
          b(n) = csnow(i, n) + r_gamma * (asnow(n - 1) + asnow(n)) * timestep;
          c(n) = -r_gamma * asnow(n) * timestep;
          r(n) = asnow(n - 1) * (tsnow(i, n - 1) - tsnow(i, n)) * timestep +
                 asnow(n) * (tsnow(i, n + 1) - tsnow(i, n)) * timestep;
        }
        n = nsnow(i);
        a(n) = -r_gamma * asnow(n - 1) * timestep;
        b(n) = csnow(i, n) + r_gamma * (asnow(n - 1) + asnow(n)) * timestep;
        c(n) = 0.0;
        r(n) = asnow(n - 1) * (tsnow(i, n - 1) - tsnow(i, n)) * timestep +
               asnow(n) * (tsoilw - tsnow(i, n)) * timestep;

        tridag(nsnow(i), nsmax, a, b, c, r, dt);

        n = nsnow(i);
        snow_soil_htf(i) = asnow(n) * (tsnow(i, n) + r_gamma * dt(n) - tsoilw);
        for (n = 1; n <= nsnow(i); ++n) tsnow(i, n) = tsnow(i, n) + dt(n);
      }

      // Melt snow in layers with temperature exceeding melting point
      for (int n = 1; n <= nsnow(i); ++n) {
        const double coldsnow = csnow(i, n) * (tm - tsnow(i, n));
        if (coldsnow < 0.0) {
          tsnow(i, n) = tm;
          double dsice = -coldsnow / lf;
          if (dsice > sice(i, n)) dsice = sice(i, n);
          ds(i, n) = (1.0 - dsice / sice(i, n)) * ds(i, n);
          sice(i, n) = sice(i, n) - dsice;
          sliq(i, n) = sliq(i, n) + dsice;
        }
      }

      // Remove snow by sublimation unless snow is beneath canopy
      if (!cansnowtile) {
        double dsice = fmax2(ei_surft(i), 0.0) * timestep;
        if (dsice > 0.0) {
          for (int n = 1; n <= nsnow(i); ++n) {
            if (dsice > sice(i, n)) {
              dsice = dsice - sice(i, n);
              sice(i, n) = 0.0;
              ds(i, n) = 0.0;
            } else {
              ds(i, n) = (1.0 - dsice / sice(i, n)) * ds(i, n);
              sice(i, n) = sice(i, n) - dsice;
              break;
            }
          }
        }
      }

      // Move liquid water in excess of holding capacity downwards or refreeze.
      double win;
      if (l_snow_infilt) {
        win = infiltration(i) + can_melt * timestep;
      } else {
        win = 0.0;
      }

      for (int n = 1; n <= nsnow(i); ++n) {
        sliq(i, n) = sliq(i, n) + win;
        win = 0.0;
        double sliqmax = snowliqcap * rho_water * ds(i, n);

        double rho_temp;
        if (ds(i, n) > eps) {
          rho_temp = fmin2(rho_ice, (sice(i, n) + sliq(i, n)) / ds(i, n));
        } else {
          rho_temp = rho_ice;
        }
        (void)rho_temp;  // only used by the l_elev_land_ice pore-closure code (not ported)

        if (sliq(i, n) > sliqmax) {
          win = sliq(i, n) - sliqmax;
          sliq(i, n) = sliqmax;
        }

        const double coldsnow = csnow(i, n) * (tm - tsnow(i, n));
        if (coldsnow > 0.0) {
          const double dsice = fmin2(sliq(i, n), coldsnow / lf);
          sliq(i, n) = sliq(i, n) - dsice;
          sice(i, n) = sice(i, n) + dsice;
          tsnow(i, n) = tsnow(i, n) + lf * dsice / csnow(i, n);
        }
      }

      // The remaining liquid water flux is melt.
      if (l_snow_infilt) {
        melt_surft(i) = (win / timestep);
      } else {
        melt_surft(i) = (win / timestep) + can_melt;
      }

      // Diagnose layer densities
      for (int n = 1; n <= nsnow(i); ++n) {
        if (ds(i, n) > eps) rho_snow(i, n) = (sice(i, n) + sliq(i, n)) / ds(i, n);
      }

      // Add snowfall and frost as layer 0.
      sice0(i) = snowfall(i);
      if (!cansnowtile) sice0(i) = snowfall(i) - fmin2(ei_surft(i), 0.0) * timestep;

      tsnow0(i) = tsnow(i, 1);
      rho0(i) = rho_snow_fresh;

      // Diagnose total snow depth and mass
      snowdepth(i) = sice0(i) / rho0(i);
      snowmass(i) = sice0(i);
      for (int n = 1; n <= nsnow(i); ++n) {
        snowdepth(i) = snowdepth(i) + ds(i, n);
        snowmass(i) = snowmass(i) + sice(i, n) + sliq(i, n);
      }
    }

    // tsoil only modified for canopy snow tiles
    t_soil1_soilt(i) = tsoilw;
  }
}

}  // namespace lfric::physics
