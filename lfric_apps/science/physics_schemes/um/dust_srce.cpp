// dust_srce and dust_calc_emiss_frac (UM boundary_layer/dust_srce.F90, dust_calc_emiss_frac.F90).
#include "science/physics_schemes/um/dust_srce.hpp"

#include <cmath>
#include <stdexcept>

#include "support/fortran.hpp"
#include "jules/modules/jules_soil_mod.hpp"
#include "jules/modules/jules_surface_types_mod.hpp"
#include "jules/modules/pftparm_mod.hpp"
#include "science/physics_schemes/um/modules/aerosol_config_mod.hpp"
#include "science/physics_schemes/um/modules/conversions_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

namespace {
// dust_parameters_mod
constexpr int ndiv = 6, ndivh = 9, ndivl = 6;
constexpr double ustd_bas[ndivh] = {0.85, 0.72, 0.59, 0.46, 0.33, 0.16, 0.14, 0.18, 0.28};
constexpr double horiz_c = 2.61, vert_a = 13.4, vert_b = -6.0, vert_c = 0.01;
constexpr double us_aa = 0.0, ust_aa = 0.0, ust_am = 1.0, clay_max = 0.1, fland_lim = 0.99999;
constexpr double u_s_min = 1.0e-5, snowmin = 1.0e-6, h_orog_limit = 150.0;
constexpr double sm_corr = 0.5;  // um_physics_init (us_am and horiz_d come from &aerosol)
}  // namespace

void dust_srce(int land_pts, int ntiles, V1<int> tile_pts, V2<int> tile_index, V1<double> fland, V2<double> tstar_tile,
               V1<double> rhostar_land, V2<double> soil_layer_moisture, V2<double> snow_tile,
               V2<double> u_s_std_tile, V2<double> mrel_land, V1<double> clay_land, V1<double> sand_land,
               V1<double> ho2r2_orog, V1<double> emsc_land, V3<double> dust_flux_tile) {
  (void)emsc_land;  // (l_dust_emp_sc is .false.)
  using jules_surface_types_mod::soil;
  const double g = planet_constants_mod::g;
  const double us_am = aerosol_config_mod::us_am, horiz_d = aerosol_config_mod::horiz_d;

  A3<double> u_s_t_tile(1, land_pts, 1, ntiles, 1, ndivh), u_s_t_dry_tile(1, land_pts, 1, ntiles, 1, ndivh),
      horiz_flux_tile(1, land_pts, 1, ntiles, 1, ndivh);
  A2<double> tot_horiz_flux_tile(1, land_pts, 1, ntiles), horiz_flux_789(1, land_pts, 1, ntiles),
      horiz_flux_1to6(1, land_pts, 1, ntiles), mrel_land_all(1, land_pts, 1, ndivh);
  A1<double> mrel7(1, land_pts), mrel8(1, land_pts), mrel9(1, land_pts), smt(1, land_pts);

  for (int idiv = 1; idiv <= ndiv; ++idiv)
    for (int m = 1; m <= ntiles; ++m)
      for (int n = 1; n <= tile_pts(m); ++n) dust_flux_tile(tile_index(n, m), m, idiv) = 0.0;
  for (int m = 1; m <= ntiles; ++m)
    for (int n = 1; n <= tile_pts(m); ++n) {
      const int l = tile_index(n, m);
      tot_horiz_flux_tile(l, m) = 0.0;
      horiz_flux_789(l, m) = 0.0;
      horiz_flux_1to6(l, m) = 0.0;
    }
  for (int idiv = 1; idiv <= ndivh; ++idiv)
    for (int m = 1; m <= ntiles; ++m)
      for (int n = 1; n <= tile_pts(m); ++n) {
        const int l = tile_index(n, m);
        u_s_t_tile(l, m, idiv) = 0.0;
        u_s_t_dry_tile(l, m, idiv) = 0.0;
        horiz_flux_tile(l, m, idiv) = 0.0;
      }

  const int soil_tile = ntiles > 1 ? soil : 1;

  // the three largest bins are a fixed fraction of the sand
  for (int l = 1; l <= land_pts; ++l) {
    mrel7(l) = sand_land(l) * 0.312;
    mrel8(l) = sand_land(l) * 0.312;
    mrel9(l) = sand_land(l) * 0.312;
    mrel_land_all(l, 7) = mrel7(l);
    mrel_land_all(l, 8) = mrel8(l);
    mrel_land_all(l, 9) = mrel9(l);
  }
  for (int idiv = 1; idiv <= ndivl; ++idiv)
    for (int l = 1; l <= land_pts; ++l) mrel_land_all(l, idiv) = mrel_land(l, idiv);

  // soil moisture correction to the threshold friction velocity
  for (int l = 1; l <= land_pts; ++l) {
    const double smt_work = soil_layer_moisture(l, 1) * sm_corr - 14.0 * clay_land(l) * clay_land(l) - 17.0 * clay_land(l);
    if (smt_work > 0.0) {
      smt(l) = frpow(1.0 + 1.21 * frpow(smt_work, .68), .5);
    } else {
      smt(l) = 1.0;
    }
  }

  for (int idiv = 1; idiv <= ndivh; ++idiv) {
    for (int m = 1; m <= ntiles; ++m) {
      for (int n = 1; n <= tile_pts(m); ++n) {
        const int l = tile_index(n, m);
        u_s_t_dry_tile(l, m, idiv) = ustd_bas[idiv - 1] * ust_am + ust_aa;
        u_s_t_tile(l, m, idiv) = ustd_bas[idiv - 1] * smt(l) * ust_am + ust_aa;
        const double us = u_s_std_tile(l, soil_tile) * us_am + us_aa;
        if ((u_s_t_tile(l, m, idiv) < us) && (fland(l) > fland_lim) && (tstar_tile(l, m) > conversions_mod::zerodegc) &&
            (snow_tile(l, m) < snowmin) && (mrel_land_all(l, idiv) > 0.0) && (ho2r2_orog(l) <= h_orog_limit) &&
            ((soil_layer_moisture(l, 1) * sm_corr < (clay_land(l) + .12) / .03)) && (us > u_s_min)) {
          const double ratio = u_s_t_tile(l, m, idiv) / us;
          horiz_flux_tile(l, m, idiv) = horiz_c * rhostar_land(l) * horiz_d * frpow(us, 3.0) * (1.0 + ratio) *
                                        (1.0 - ratio * ratio) * mrel_land_all(l, idiv) / g;
          tot_horiz_flux_tile(l, m) = tot_horiz_flux_tile(l, m) + horiz_flux_tile(l, m, idiv);
        }
      }
    }
  }

  for (int m = 1; m <= ntiles; ++m)
    for (int n = 1; n <= tile_pts(m); ++n) {
      const int l = tile_index(n, m);
      horiz_flux_789(l, m) = horiz_flux_tile(l, m, 7) + horiz_flux_tile(l, m, 8) + horiz_flux_tile(l, m, 9);
      horiz_flux_1to6(l, m) = horiz_flux_tile(l, m, 1) + horiz_flux_tile(l, m, 2) + horiz_flux_tile(l, m, 3) +
                              horiz_flux_tile(l, m, 4) + horiz_flux_tile(l, m, 5) + horiz_flux_tile(l, m, 6);
    }

  // l_fix_size_dist and l_twobin_dust are .false.: the size distribution follows the soil ancillary
  for (int idiv = 1; idiv <= ndiv; ++idiv)
    for (int m = 1; m <= ntiles; ++m)
      for (int n = 1; n <= tile_pts(m); ++n) {
        const int l = tile_index(n, m);
        if ((snow_tile(l, m) < snowmin) && (mrel_land(l, idiv) > 0.0) && (horiz_flux_1to6(l, m) > 0.0)) {
          dust_flux_tile(l, m, idiv) = vert_c * (1.0 + horiz_flux_789(l, m) / horiz_flux_1to6(l, m)) * horiz_flux_tile(l, m, idiv);
        }
        // l_dust_clay_as_max is .false.
        dust_flux_tile(l, m, idiv) = dust_flux_tile(l, m, idiv) * frpow(10.0, vert_a * fmin2(clay_land(l), clay_max) + vert_b);
      }

  // l_dust_emp_sc is .false.
  for (int idiv = 1; idiv <= ndiv; ++idiv)
    for (int m = 1; m <= ntiles; ++m)
      for (int n = 1; n <= tile_pts(m); ++n) {
        const int l = tile_index(n, m);
        dust_flux_tile(l, m, idiv) = dust_flux_tile(l, m, idiv) * fland(l);
      }
}

void dust_calc_emiss_frac(int land_pts, int ntiles, V1<int> tile_pts, V2<int> tile_index, V2<double> frac,
                          V2<double> lai_ft, V2<double> dust_emiss_frac) {
  using jules_surface_types_mod::npft;
  using jules_surface_types_mod::soil;
  if (ntiles == 1) throw std::runtime_error("dust_calc_emiss_frac: ntiles == 1 not ported");
  A2<double> rfracbs(1, land_pts, 1, npft);
  for (int m = 1; m <= ntiles; ++m)
    for (int l = 1; l <= land_pts; ++l) dust_emiss_frac(l, m) = 0.0;
  for (int m = 1; m <= npft; ++m)
    for (int l = 1; l <= land_pts; ++l) rfracbs(l, m) = 0.0;
  // dust_veg_emiss == 1
  for (int m = 1; m <= npft; ++m)
    for (int n = 1; n <= tile_pts(m); ++n) {
      const int l = tile_index(n, m);
      rfracbs(l, m) = std::exp(-lai_ft(l, m) / 2.0);
    }
  for (int m = 1; m <= npft; ++m)
    for (int n = 1; n <= tile_pts(m); ++n) {
      const int l = tile_index(n, m);
      dust_emiss_frac(l, m) = pftparm::dust_veg_scj[m - 1] * frac(l, m) * rfracbs(l, m);
    }
  {
    const int m = soil;
    for (int n = 1; n <= tile_pts(m); ++n) {
      const int l = tile_index(n, m);
      dust_emiss_frac(l, m) = frac(l, m);
    }
  }
}

}  // namespace lfric::physics
