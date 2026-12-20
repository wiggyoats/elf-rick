// surf_hyd (JULES jules/science/soil/surf_hyd_jls_mod.f90).
#include "physics/jules/surf_hyd_jls.hpp"

#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/jules/frunoff_jls.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/jules_surface_types_mod.hpp"
#include "physics/jules/sieve_jls.hpp"

namespace lfric::physics {

namespace {
// Column n of a (npnts,k) view as a 1-based (npnts) vector: the Fortran actual argument x(:,n).
template <class T>
V1<T> col(V2<T> a, int n) {
  return {&a(1, n), 1, a.n1};
}
}  // namespace

void surf_hyd(int land_pts, int nsurft, int sm_levels, int soil_pts, double timestep, bool l_top, bool l_pdm,
              V1<int> surft_pts, V2<int> surft_index, V1<int> soil_index, V2<double> catch_surft,
              V2<double> ecan_surft, V2<double> tile_frac, V1<double> non_lake_frac, V2<double> infil_surft,
              V1<double> con_rain_land, V1<double> ls_rain_land, V1<double> con_rainfrac_land,
              V1<double> ls_rainfrac_land, V2<double> melt_surft, V1<double> slope_gb, V1<double> snow_melt,
              V2<double> fsat_soilt, V3<double> smvcst_soilt, V3<double> sthf_soilt, V3<double> sthu_soilt,
              V2<double> canopy_surft, V1<double> canopy_gb, V2<double> dsmc_dt_soilt, V1<double> surf_roff_gb,
              V1<double> tot_tfall_gb, V2<double> tot_tfall_surft, V2<double> dun_roff_soilt,
              V2<double> surf_roff_soilt) {
  (void)sm_levels;
  (void)slope_gb;
  (void)smvcst_soilt;
  (void)sthf_soilt;
  (void)sthu_soilt;
  (void)soil_index;
  constexpr int nsoilt = 1;  // ancil_info nsoilt
  const bool l_point_data = jules_surface_mod::l_point_data;
  const bool l_flake_model = jules_surface_mod::l_flake_model;
  const int lake = jules_surface_types_mod::lake;

  surft_pts.lo = 1;
  surft_index = rebound(surft_index, 1, surft_index.n1, 1);
  catch_surft = rebound(catch_surft, 1, catch_surft.n1, 1);
  ecan_surft = rebound(ecan_surft, 1, ecan_surft.n1, 1);
  tile_frac = rebound(tile_frac, 1, tile_frac.n1, 1);
  non_lake_frac.lo = 1;
  infil_surft = rebound(infil_surft, 1, infil_surft.n1, 1);
  con_rain_land.lo = 1;
  ls_rain_land.lo = 1;
  con_rainfrac_land.lo = 1;
  ls_rainfrac_land.lo = 1;
  melt_surft = rebound(melt_surft, 1, melt_surft.n1, 1);
  snow_melt.lo = 1;
  fsat_soilt = rebound(fsat_soilt, 1, fsat_soilt.n1, 1);
  canopy_surft = rebound(canopy_surft, 1, canopy_surft.n1, 1);
  canopy_gb.lo = 1;
  dsmc_dt_soilt = rebound(dsmc_dt_soilt, 1, dsmc_dt_soilt.n1, 1);
  surf_roff_gb.lo = 1;
  tot_tfall_gb.lo = 1;
  tot_tfall_surft = rebound(tot_tfall_surft, 1, tot_tfall_surft.n1, 1);
  dun_roff_soilt = rebound(dun_roff_soilt, 1, dun_roff_soilt.n1, 1);
  surf_roff_soilt = rebound(surf_roff_soilt, 1, surf_roff_soilt.n1, 1);

  A1<double> can_cond(1, land_pts), frac_cov(1, land_pts);
  A2<double> surf_roff_surft(1, land_pts, 1, nsurft);

  // Assume snowmelt and evaporation cover 100% of the gridbox. Zero cumulative stores.
  for (int i = 1; i <= land_pts; ++i) {
    frac_cov(i) = 1.0;
    tot_tfall_gb(i) = 0.0;
    surf_roff_gb(i) = 0.0;
  }
  for (int j = 1; j <= nsoilt; ++j) {
    for (int i = 1; i <= land_pts; ++i) {
      dsmc_dt_soilt(i, j) = 0.0;
      dun_roff_soilt(i, j) = 0.0;
    }
  }
  for (int j = 1; j <= nsurft; ++j) {
    for (int i = 1; i <= land_pts; ++i) {
      surf_roff_surft(i, j) = 0.0;
      tot_tfall_surft(i, j) = 0.0;
    }
  }

  // Reduce canopy water content by evaporation
  for (int n = 1; n <= nsurft; ++n) {
    for (int j = 1; j <= surft_pts(n); ++j) {
      const int i = surft_index(j, n);
      if (ecan_surft(i, n) > 0.0) {
        canopy_surft(i, n) = fmax2(canopy_surft(i, n) - ecan_surft(i, n) * timestep, 0.0);
      }
    }
  }

  if (l_point_data) {
    // Using point precipitation data.
    for (int n = 1; n <= nsurft; ++n) {
      for (int j = 1; j <= surft_pts(n); ++j) {
        const int i = surft_index(j, n);
        double tfall, s_roff;
        // Calculate total downward flux of liquid water.
        double r = ls_rain_land(i) + con_rain_land(i);
        // Add any condensation
        if (ecan_surft(i, n) < 0.0) r = r - ecan_surft(i, n);
        // Calculate throughfall.
        if (r <= catch_surft(i, n) / timestep && catch_surft(i, n) > 0) {
          tfall = r * canopy_surft(i, n) / catch_surft(i, n);
        } else {
          tfall = r - (catch_surft(i, n) - canopy_surft(i, n)) / timestep;
        }
        // Update canopy water content.
        canopy_surft(i, n) = canopy_surft(i, n) + (r - tfall) * timestep;
        // Add melt to throughfall before calculation of runoff.
        tfall = tfall + melt_surft(i, n);
        // Calculate surface runoff.
        if (tfall > infil_surft(i, n)) {
          s_roff = tfall - infil_surft(i, n);
        } else {
          s_roff = 0.0;
        }

        if (!(l_flake_model && n == lake)) {
          // Don't include melt in throughfall.
          tot_tfall_gb(i) = tot_tfall_gb(i) + (tfall - melt_surft(i, n)) * tile_frac(i, n);
          surf_roff_gb(i) = surf_roff_gb(i) + s_roff * tile_frac(i, n);
        }

        // Tiled runoff and throughfall.
        tot_tfall_surft(i, n) = tfall - melt_surft(i, n);
        surf_roff_surft(i, n) = s_roff;
      }
    }
  } else {
    // Using area-average precipitation data. Assume spatial distribution.
    for (int n = 1; n <= nsurft; ++n) {
      // Surface runoff of snowmelt, assumed to cover 100% of tile
      frunoff(land_pts, surft_pts(n), n, nsurft, timestep, col(surft_index, n), frac_cov, col(catch_surft, n),
              col(catch_surft, n), col(infil_surft, n), col(melt_surft, n), col(tile_frac, n), surf_roff_gb,
              col(surf_roff_surft.view(), n));

      // Define canopy condensation when evaporation is negative
      for (int j = 1; j <= surft_pts(n); ++j) {
        const int i = surft_index(j, n);
        if (ecan_surft(i, n) < 0.0) {
          can_cond(i) = -ecan_surft(i, n);
        } else {
          can_cond(i) = 0.0;
        }
      }

      // Canopy interception, throughfall and surface runoff for condensation, assumed to cover 100% of gridbox
      sieve(land_pts, surft_pts(n), n, nsurft, timestep, col(surft_index, n), frac_cov, col(catch_surft, n),
            can_cond, col(tile_frac, n), col(canopy_surft, n), tot_tfall_gb, col(tot_tfall_surft, n));

      frunoff(land_pts, surft_pts(n), n, nsurft, timestep, col(surft_index, n), frac_cov, col(catch_surft, n),
              col(canopy_surft, n), col(infil_surft, n), can_cond, col(tile_frac, n), surf_roff_gb,
              col(surf_roff_surft.view(), n));

      // Canopy interception, throughfall and surface runoff for large-scale rain, assumed to cover
      // "ls_rainfrac_land" of gridbox
      sieve(land_pts, surft_pts(n), n, nsurft, timestep, col(surft_index, n), ls_rainfrac_land,
            col(catch_surft, n), ls_rain_land, col(tile_frac, n), col(canopy_surft, n), tot_tfall_gb,
            col(tot_tfall_surft, n));

      frunoff(land_pts, surft_pts(n), n, nsurft, timestep, col(surft_index, n), ls_rainfrac_land,
              col(catch_surft, n), col(canopy_surft, n), col(infil_surft, n), ls_rain_land, col(tile_frac, n),
              surf_roff_gb, col(surf_roff_surft.view(), n));

      // Canopy interception, throughfall and surface runoff for convective rain, assumed to cover
      // fraction "con_rainfrac_land" of gridbox
      sieve(land_pts, surft_pts(n), n, nsurft, timestep, col(surft_index, n), con_rainfrac_land,
            col(catch_surft, n), con_rain_land, col(tile_frac, n), col(canopy_surft, n), tot_tfall_gb,
            col(tot_tfall_surft, n));

      frunoff(land_pts, surft_pts(n), n, nsurft, timestep, col(surft_index, n), con_rainfrac_land,
              col(catch_surft, n), col(canopy_surft, n), col(infil_surft, n), con_rain_land, col(tile_frac, n),
              surf_roff_gb, col(surf_roff_surft.view(), n));
    }
  }

  if (l_flake_model) {
    for (int i = 1; i <= land_pts; ++i) {
      if (non_lake_frac(i) > 2.220446049250313e-16) {  // EPSILON(0.0)
        tot_tfall_gb(i) = tot_tfall_gb(i) / non_lake_frac(i);
        surf_roff_gb(i) = surf_roff_gb(i) / non_lake_frac(i);
      }
    }
  }

  // nsoilt == 1: there is only one soil tile (the nsoilt > 1 branch is not present: nsoilt is fixed at 1)
  {
    const int m = 1;

    // Saturation excess runoff through PDM
    if (soil_pts > 0 && l_pdm) throw std::runtime_error("surf_hyd: l_pdm (pdm) not ported");

    if (l_top) {
      for (int i = 1; i <= land_pts; ++i) {
        dun_roff_soilt(i, m) = fsat_soilt(i, m) * (tot_tfall_gb(i) + snow_melt(i) - surf_roff_gb(i));
      }
    }

    for (int i = 1; i <= land_pts; ++i) {
      if (l_top || l_pdm) {
        surf_roff_gb(i) = surf_roff_gb(i) + dun_roff_soilt(i, m);
      }
      dsmc_dt_soilt(i, m) = tot_tfall_gb(i) + snow_melt(i) - surf_roff_gb(i);
      // Copy the final answers across to the _soilt version so they can be used elsewhere.
      surf_roff_soilt(i, m) = surf_roff_gb(i);
    }
  }

  // Calculate GBM canopy water content
  for (int i = 1; i <= land_pts; ++i) canopy_gb(i) = 0.0;
  for (int n = 1; n <= nsurft; ++n) {
    for (int j = 1; j <= surft_pts(n); ++j) {
      const int i = surft_index(j, n);
      canopy_gb(i) = canopy_gb(i) + (tile_frac(i, n) * canopy_surft(i, n));
    }
  }
}

}  // namespace lfric::physics
