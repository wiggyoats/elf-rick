// jules_land_sf_implicit (JULES jules/science/surface/jules_land_sf_implicit.jls.f90), no land points.
#include "jules/jules_land_sf_implicit_jls.hpp"

#include <stdexcept>
#include <vector>

#include "jules/modules/csigma_mod.hpp"
#include "jules/modules/jules_snow_mod.hpp"
#include "jules/modules/jules_surface_mod.hpp"
#include "jules/modules/jules_surface_types_mod.hpp"
#include "jules/sf_evap_jls.hpp"
#include "jules/sf_melt_jls.hpp"
#include "support/fortran.hpp"
#include "jules/host/planet_constants_mod.hpp"
#include "jules/host/timestep_mod.hpp"
#include "jules/host/water_constants_mod.hpp"

#include "jules/modules/theta_field_sizes_mod.hpp"

namespace lfric::physics {

void jules_land_sf_implicit(int land_pts, V2<double> ei_land, V2<double> surf_ht_flux_land) {
  const int ni = theta_field_sizes::t_i_length, nj = theta_field_sizes::t_j_length;
  if (land_pts > 0) throw std::runtime_error("jules_land_sf_implicit: land points not ported");
  // sf_evap and sf_melt only act on the land points: none
  for (int j = 1; j <= nj; ++j)
    for (int i = 1; i <= ni; ++i) {
      ei_land(i, j) = 0.0;
      // snowmelt(i,j) = 0.0 (only used for the snomlt_surf_htf diagnostic, which the kernel makes zero without land)
    }
  for (int j = 1; j <= nj; ++j)
    for (int i = 1; i <= ni; ++i) surf_ht_flux_land(i, j) = 0.0;
}

namespace {
template <class T>
V1<T> col(V2<T> a, int n) {
  return V1<T>{&a(a.lo1, n), a.lo1, a.n1};
}
template <class T>
V1<T> col(A2<T>& a, int n) {
  return col(V2<T>(a), n);
}
}  // namespace

void jules_land_sf_implicit_land(LandState& L, V2<double> flandg, double r_gamma, V2<double> dtrdz_charney_grid_1,
                                 V2<double> lw_down, V2<double> fqw_1, V2<double> ftl_1, strnewsfdiag& sf_diag,
                                 V2<double> ei_land, V2<double> surf_ht_flux_land, V2<double> tstar_land) {
  using csigma::sbcon;
  using jules_host::planet_constants_mod::cp;
  using jules_host::planet_constants_mod::ls;
  using jules_host::water_constants_mod::lc;
  using jules_host::water_constants_mod::lf;
  const int ni = theta_field_sizes::t_i_length, nj = theta_field_sizes::t_j_length;
  const int land_pts = L.land_pts, nsurft = L.nsurft;
  const double timestep = timestep_mod::timestep;
  if (jules_surface_mod::l_flake_model) throw std::runtime_error("jules_land_sf_implicit: l_flake_model not ported");
  V1<int> land_index = L.land_index;
  V2<int> surft_index = L.surft_index;
  V1<int> surft_pts = L.surft_pts;
  V2<double> tile_frac = L.frac_surft;

  // The sensible heat flux of the tiles in Watts per square metre
  for (int n = 1; n <= nsurft; ++n)
    for (int k = 1; k <= surft_pts(n); ++k) {
      const int l = surft_index(k, n);
      L.ftl_surft(l, n) = cp * L.ftl_surft(l, n);
    }

  // (l_neg_tstar is .false.) Update the surface temperature with the implicit increment
  for (int n = 1; n <= nsurft; ++n)
    for (int k = 1; k <= surft_pts(n); ++k) {
      const int l = surft_index(k, n);
      L.tstar_surft_old(l, n) = L.tstar_surft(l, n);
      L.tstar_surft(l, n) = L.tstar_surft_old(l, n) + L.dtstar_surft(l, n);
    }

  for (int l = 1; l <= land_pts; ++l) L.non_lake_frac(l) = 1.0;

  A2<double> elake_surft(1, land_pts, 1, nsurft);
  sf_evap(land_pts, nsurft, land_index, surft_index, surft_pts, L.sm_levels, L.fland, L.ashtf_prime_surft,
          L.canopy_surft, dtrdz_charney_grid_1, L.flake, L.fracaero_t, L.fracaero_s, L.snow_surft, L.resfs, L.resft,
          L.rhokh_surft, tile_frac, L.non_irrig_frac, L.smc_soilt, L.wt_ext_surft, timestep, r_gamma, fqw_1,
          L.fqw_surft, ftl_1, L.ftl_surft, L.tstar_surft, L.ecan_ij, L.ecan_surft, elake_surft, L.esoil_ij_soilt,
          L.esoil_surft, L.ei_surft, L.ext_soilt, sf_diag, L.non_lake_frac);

  for (int j = 1; j <= nj; ++j)
    for (int i = 1; i <= ni; ++i) {
      ei_land(i, j) = 0.0;
      if (sf_diag.smlt) sf_diag.snomlt_surf_htf(i, j) = 0.0;  // (it holds snowmelt until the flux is made)
    }

  // Snow and ice melt
  for (int n = 1; n <= nsurft; ++n) {
    sf_melt(land_pts, land_index, col(surft_index, n), surft_pts(n), flandg, col(L.alpha1, n),
            col(L.ashtf_prime_surft, n), dtrdz_charney_grid_1, col(L.fracaero_s, n), col(L.resft, n),
            col(L.rhokh_surft, n), col(tile_frac, n), timestep, r_gamma, col(L.ei_surft, n), fqw_1, ftl_1,
            col(L.fqw_surft, n), col(L.ftl_surft, n), col(L.tstar_surft, n), col(L.snow_surft, n),
            col(L.snowdep_surft, n), col(L.melt_surft, n), col(L.snowinc_surft, n));
    for (int k = 1; k <= surft_pts(n); ++k) {
      const int l = surft_index(k, n);
      const int j = (land_index(l) - 1) / ni + 1;
      const int i = land_index(l) - (j - 1) * ni;
      ei_land(i, j) = ei_land(i, j) + tile_frac(l, n) * L.ei_surft(l, n);
      if (sf_diag.smlt) sf_diag.snomlt_surf_htf(i, j) = sf_diag.snomlt_surf_htf(i, j) + tile_frac(l, n) * L.melt_surft(l, n);
    }
  }
  if (sf_diag.smlt)
    for (int j = 1; j <= nj; ++j)
      for (int i = 1; i <= ni; ++i) sf_diag.snomlt_surf_htf(i, j) = lf * sf_diag.snomlt_surf_htf(i, j);

  for (int j = 1; j <= nj; ++j)
    for (int i = 1; i <= ni; ++i) surf_ht_flux_land(i, j) = 0.0;
  for (int l = 1; l <= land_pts; ++l) {
    const int j = (land_index(l) - 1) / ni + 1;
    const int i = land_index(l) - (j - 1) * ni;
    tstar_land(i, j) = 0.0;
  }
  for (int n = 1; n <= nsurft; ++n)
    for (int l = 1; l <= land_pts; ++l) {
      L.radnet_surft(l, n) = 0.0;
      L.le_surft(l, n) = 0.0;
    }

  // Net radiation (with the skyview factor when l_skyview)
  for (int n = 1; n <= nsurft; ++n)
    for (int k = 1; k <= surft_pts(n); ++k) {
      const int l = surft_index(k, n);
      const int j = (land_index(l) - 1) / ni + 1;
      const int i = land_index(l) - (j - 1) * ni;
      if (L.l_skyview)
        L.radnet_surft(l, n) =
            L.sw_surft(l, n) + L.emis_surft(l, n) * L.sky(i, j) *
                                   (lw_down(i, j) + L.lw_down_elevcorr_surft(l, n) -
                                    sbcon * fipow(L.tstar_surft(l, n), 4));
      else
        L.radnet_surft(l, n) =
            L.sw_surft(l, n) + L.emis_surft(l, n) * (lw_down(i, j) + L.lw_down_elevcorr_surft(l, n) -
                                                     sbcon * fipow(L.tstar_surft(l, n), 4));
    }

  // The longwave fluxes of the tiles (diagnostics)
  if (sf_diag.l_lw_surft) {
    for (int n = 1; n <= nsurft; ++n)
      for (int l = 1; l <= land_pts; ++l) {
        sf_diag.lw_up_surft(l, n) = 0.0;
        sf_diag.lw_down_surft(l, n) = 0.0;
      }
    for (int n = 1; n <= nsurft; ++n)
      for (int k = 1; k <= surft_pts(n); ++k) {
        const int l = surft_index(k, n);
        const int j = (land_index(l) - 1) / ni + 1;
        const int i = land_index(l) - (j - 1) * ni;
        if (L.l_skyview) {
          sf_diag.lw_up_surft(l, n) = L.emis_surft(l, n) * L.sky(i, j) * sbcon * fipow(L.tstar_surft(l, n), 4) +
                                      (1.0 - L.emis_surft(l, n)) * L.sky(i, j) * (lw_down(i, j) + L.lw_down_elevcorr_surft(l, n));
          sf_diag.lw_down_surft(l, n) = L.sky(i, j) * (lw_down(i, j) + L.lw_down_elevcorr_surft(l, n));
        } else {
          sf_diag.lw_up_surft(l, n) = L.emis_surft(l, n) * sbcon * fipow(L.tstar_surft(l, n), 4) +
                                      (1.0 - L.emis_surft(l, n)) * (lw_down(i, j) + L.lw_down_elevcorr_surft(l, n));
          sf_diag.lw_down_surft(l, n) = lw_down(i, j) + L.lw_down_elevcorr_surft(l, n);
        }
      }
  }

  // lake_evap (lake_water_conserve_method = use_elake_surft)
  const int lake = jules_surface_types_mod::lake;
  for (int l = 1; l <= land_pts; ++l) L.lake_evap(l) = elake_surft(l, lake);

  std::vector<double> canhc_surf(land_pts + 1);
  for (int n = 1; n <= nsurft; ++n)
    for (int k = 1; k <= surft_pts(n); ++k) {
      const int l = surft_index(k, n);
      const int j = (land_index(l) - 1) / ni + 1;
      const int i = land_index(l) - (j - 1) * ni;
      canhc_surf[l] = L.canhc_surft(l, n);
      const bool cansnow = n <= int(jules_snow_mod::cansnowtile.size()) && jules_snow_mod::cansnowtile[n - 1];
      if (!cansnow && jules_snow_mod::l_snow_nocan_hc && L.nsmax > 0 && L.nsnow_surft(l, n) > 0) canhc_surf[l] = 0.0;
      L.fqw_surft(l, n) = L.ecan_surft(l, n) + L.esoil_surft(l, n) + elake_surft(l, n) + L.ei_surft(l, n);
      L.le_surft(l, n) = lc * L.ecan_surft(l, n) + lc * L.esoil_surft(l, n) + lc * elake_surft(l, n) +
                         ls * L.ei_surft(l, n);
      L.surf_ht_store_surft(l, n) = (canhc_surf[l] / timestep) * (L.tstar_surft(l, n) - L.tstar_surft_old(l, n));
      L.surf_htf_surft(l, n) = L.radnet_surft(l, n) + L.anthrop_heat_surft(l, n) - L.ftl_surft(l, n) -
                               L.le_surft(l, n) - lf * (L.melt_surft(l, n) + 0.0) - L.surf_ht_store_surft(l, n);
      surf_ht_flux_land(i, j) = surf_ht_flux_land(i, j) + tile_frac(l, n) * L.surf_htf_surft(l, n);
      tstar_land(i, j) = tstar_land(i, j) + tile_frac(l, n) * L.tstar_surft(l, n);
    }
}

}  // namespace lfric::physics
