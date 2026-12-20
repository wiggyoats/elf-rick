// sf_evap (JULES jules/science/surface/sf_evap_jls.f90), nsoilt = 1, no irrigation, no flake model,
// i_fix_neg_snow = none.
#include "physics/jules/sf_evap_jls.hpp"

#include <limits>
#include <stdexcept>
#include <vector>

#include "physics/jules/modules/jules_science_fixes_mod.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/theta_field_sizes_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/um/modules/water_constants_mod.hpp"

namespace lfric::physics {

void sf_evap(int land_pts, int nsurft, V1<int> land_index, V2<int> surft_index, V1<int> surft_pts, int sm_levels,
             V1<double> fland, V2<double> ashtf_prime_surft, V2<double> canopy, V2<double> dtrdz_1, V2<double> flake,
             V2<double> fracaero_t, V2<double> fracaero_s, V2<double> snow_surft, V2<double> resfs, V2<double> resft,
             V2<double> rhokh_1, V2<double> tile_frac, V1<double> non_irrig_frac, V2<double> smc_soilt,
             V3<double> wt_ext_surft, double timestep, double r_gamma, V2<double> fqw_1, V2<double> fqw_surft,
             V2<double> ftl_1, V2<double> ftl_surft, V2<double> tstar_surft, V2<double> ecan, V2<double> ecan_surft,
             V2<double> elake_surft, V3<double> esoil_soilt, V2<double> esoil_surft, V2<double> ei_surft,
             V3<double> ext_soilt, strnewsfdiag& sf_diag, V1<double> non_lake_frac) {
  using planet_constants_mod::cp;
  using water_constants_mod::lc;
  using water_constants_mod::lf;
  using water_constants_mod::tm;
  (void)fracaero_s;
  (void)non_lake_frac;
  const int ni = theta_field_sizes::t_i_length, nj = theta_field_sizes::t_j_length;
  if (jules_science_fixes_mod::i_fix_neg_snow != jules_science_fixes_mod::ip_fix_neg_snow_none)
    throw std::runtime_error("sf_evap: i_fix_neg_snow /= none not ported");
  if (jules_surface_mod::l_flake_model) throw std::runtime_error("sf_evap: l_flake_model not ported");
  if (sf_diag.l_et_stom || sf_diag.l_et_stom_surft) throw std::runtime_error("sf_evap: et_stom diagnostics not ported");
  const double eps = std::numeric_limits<double>::epsilon();

  std::vector<double> dfqw(land_pts + 1), dftl(land_pts + 1);
  std::vector<double> e_surft_old(std::size_t(land_pts) * nsurft + 1, 0.0), le_surft_old(std::size_t(land_pts) * nsurft + 1, 0.0);
  auto lx = [&](int l, int n) { return std::size_t(l - 1) + std::size_t(n - 1) * land_pts; };

  for (int n = 1; n <= nsurft; ++n)
    for (int l = 1; l <= land_pts; ++l) {
      ecan_surft(l, n) = 0.0;
      esoil_surft(l, n) = 0.0;
      elake_surft(l, n) = 0.0;
      ei_surft(l, n) = 0.0;
    }

  // Save the old values of the surface fluxes
  for (int n = 1; n <= nsurft; ++n)
    for (int k = 1; k <= surft_pts(n); ++k) {
      const int l = surft_index(k, n);
      e_surft_old[lx(l, n)] = fqw_surft(l, n);
      if (snow_surft(l, n) > 0.0) le_surft_old[lx(l, n)] = (lc + lf) * fqw_surft(l, n);
      else le_surft_old[lx(l, n)] = lc * fqw_surft(l, n);
    }

  // Sublimation of snow
  for (int n = 1; n <= nsurft; ++n)
    for (int k = 1; k <= surft_pts(n); ++k) {
      const int l = surft_index(k, n);
      if (snow_surft(l, n) > 0.0) {
        ei_surft(l, n) = fqw_surft(l, n);
        const double edt = ei_surft(l, n) * timestep;
        if (edt > snow_surft(l, n)) ei_surft(l, n) = snow_surft(l, n) / timestep;
        fqw_surft(l, n) = fqw_surft(l, n) - ei_surft(l, n);
      }
    }

  // Grid-box accumulators
  for (int j = 1; j <= nj; ++j)
    for (int i = 1; i <= ni; ++i) {
      ecan(i, j) = 0.0;
      esoil_soilt(i, j, 1) = 0.0;
    }

  // Partition the remaining flux between canopy, soil and lake evaporation
  for (int n = 1; n <= nsurft; ++n)
    for (int k = 1; k <= surft_pts(n); ++k) {
      const int l = surft_index(k, n);
      const int j = (land_index(l) - 1) / ni + 1;
      const int i = land_index(l) - (j - 1) * ni;
      if (fqw_surft(l, n) > 0.0) {
        esoil_surft(l, n) = (1.0 - flake(l, n)) * (1.0 - fracaero_t(l, n)) * resfs(l, n) * fqw_surft(l, n) / resft(l, n);
        elake_surft(l, n) = flake(l, n) * fqw_surft(l, n) / resft(l, n);
        ecan_surft(l, n) = (1.0 - flake(l, n)) * fracaero_t(l, n) * fqw_surft(l, n) / resft(l, n);
        const double edt = ecan_surft(l, n) * timestep;
        if (edt > canopy(l, n)) {
          esoil_surft(l, n) = (1.0 - flake(l, n)) * (1.0 - fracaero_t(l, n) * canopy(l, n) / edt) * resfs(l, n) *
                              fqw_surft(l, n) / resft(l, n);
          ecan_surft(l, n) = canopy(l, n) / timestep;
        }
      } else if (snow_surft(l, n) <= 0.0) {
        // Dew formation: deposited on the canopy (or lake) above freezing, as frost below
        if (tstar_surft(l, n) >= tm) {
          ecan_surft(l, n) = (1.0 - flake(l, n)) * fqw_surft(l, n);
          elake_surft(l, n) = flake(l, n) * fqw_surft(l, n);
        } else {
          ei_surft(l, n) = fqw_surft(l, n);
        }
      }
      ecan(i, j) = ecan(i, j) + tile_frac(l, n) * ecan_surft(l, n);
      esoil_soilt(i, j, 1) = esoil_soilt(i, j, 1) + tile_frac(l, n) * esoil_surft(l, n);
    }

  // Limit the soil evaporation to the available soil moisture
  for (int l = 1; l <= land_pts; ++l) {
    const int j = (land_index(l) - 1) / ni + 1;
    const int i = land_index(l) - (j - 1) * ni;
    const double edt = esoil_soilt(i, j, 1) * timestep;
    if (edt > smc_soilt(l, 1)) {
      for (int n = 1; n <= nsurft; ++n) esoil_surft(l, n) = smc_soilt(l, 1) * esoil_surft(l, n) / edt;
      esoil_soilt(i, j, 1) = smc_soilt(l, 1) / timestep;
    }
  }

  // Extraction of water from the soil layers
  for (int m = 1; m <= sm_levels; ++m) {
    for (int l = 1; l <= land_pts; ++l) ext_soilt(l, 1, m) = 0.0;
    for (int n = 1; n <= nsurft; ++n)
      for (int k = 1; k <= surft_pts(n); ++k) {
        const int l = surft_index(k, n);
        ext_soilt(l, 1, m) = ext_soilt(l, 1, m) + tile_frac(l, n) * wt_ext_surft(l, m, n) * esoil_surft(l, n);
      }
    // (l_aggregate is false)
    for (int l = 1; l <= land_pts; ++l)
      if (non_irrig_frac(l) > eps)
        ext_soilt(l, 1, m) = ext_soilt(l, 1, m) / non_irrig_frac(l);
  }

  // Update the surface temperature and the grid-box fluxes for the changed latent heat flux
  for (int l = 1; l <= land_pts; ++l) {
    dftl[l] = 0.0;
    dfqw[l] = 0.0;
  }
  for (int n = 1; n <= nsurft; ++n)
    for (int k = 1; k <= surft_pts(n); ++k) {
      const int l = surft_index(k, n);
      const int j = (land_index(l) - 1) / ni + 1;
      const int i = land_index(l) - (j - 1) * ni;
      const double rhokh1_prime = 1.0 / (1.0 / rhokh_1(l, n) + r_gamma * dtrdz_1(i, j));
      const double diff_lat_htf = (lc + lf) * ei_surft(l, n) + lc * ecan_surft(l, n) + lc * esoil_surft(l, n) +
                                  lc * elake_surft(l, n) - le_surft_old[lx(l, n)];
      const double dtstar = -diff_lat_htf / (cp * rhokh1_prime + ashtf_prime_surft(l, n));
      const double diff_sens_htf = cp * rhokh1_prime * dtstar;
      ftl_surft(l, n) = ftl_surft(l, n) + diff_sens_htf;
      tstar_surft(l, n) = tstar_surft(l, n) + dtstar;
      dftl[l] = dftl[l] + tile_frac(l, n) * diff_sens_htf;
      dfqw[l] = dfqw[l] + tile_frac(l, n) * (ecan_surft(l, n) + esoil_surft(l, n) + ei_surft(l, n) +
                                             elake_surft(l, n) - e_surft_old[lx(l, n)]);
    }
  for (int l = 1; l <= land_pts; ++l) {
    const int j = (land_index(l) - 1) / ni + 1;
    const int i = land_index(l) - (j - 1) * ni;
    ftl_1(i, j) = ftl_1(i, j) + fland(l) * dftl[l];
    fqw_1(i, j) = fqw_1(i, j) + fland(l) * dfqw[l];
  }
}

}  // namespace lfric::physics
