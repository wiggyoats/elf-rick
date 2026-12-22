// jules_ssi_sf_implicit (JULES jules/science/surface/jules_ssi_sf_implicit.jls.f90).
#include "jules/jules_ssi_sf_implicit_jls.hpp"

#include <stdexcept>

#include "support/fortran.hpp"
#include "jules/modules/csigma_mod.hpp"
#include "jules/modules/jules_sea_seaice_mod.hpp"
#include "jules/modules/jules_snow_mod.hpp"
#include "jules/sf_melt_jls.hpp"
#include "jules/host/timestep_mod.hpp"
#include "jules/modules/jules_surface_mod.hpp"
#include "jules/modules/theta_field_sizes_mod.hpp"
#include "jules/sice_htf_jls.hpp"
#include "jules/host/planet_constants_mod.hpp"
#include "jules/host/water_constants_mod.hpp"

namespace lfric::physics {

void jules_ssi_sf_implicit(int nice, int nice_use, V2<double> flandg, V2<double> ice_fract, V3<double> ice_fract_ncat,
                           V3<double> ice_fract_cat_use, V3<double> di_ncat, V2<double> sstfrz, V2<double> lw_down,
                           bool l_correct, V3<double> fqw_ice, V3<double> ftl_ice, V3<double> tstar_sice_cat,
                           V2<double> tstar_ssi, V2<double> tstar_sea, V3<double> radnet_sice, V3<double> ti,
                           strnewsfdiag& sf_diag, V2<double> ti_gb, V3<double> sea_ice_htf,
                           V3<double> surf_ht_flux_sice, V2<double> tstar_sice, V2<double> e_sea, V2<double> h_sea,
                           V3<double> ei_sice, V2<double> surf_ht_flux_sice_sm, V2<double> ei_sice_sm,
                           V2<double> tstar_ssi_old, V3<double> sice_melt, V2<int> ocn_cpl_point,
                           V1<int> sice_pts_ncat, int sice_pts, V2<double> sw_sicat, double r_gamma,
                           V3<double> alpha1_sice, V3<double> ashtf_prime, V2<double> dtrdz_charney_grid_1,
                           V3<double> rhokh_sice, V2<double> fqw_1, V2<double> ftl_1, V3<double> dtstar_sice,
                           V1<int> ssi_index, V1<int> sice_index, V2<int> sice_index_ncat, V2<double> fssi_ij,
                           V1<double> sice_frac, V2<double> sice_frac_ncat, V2<double> dtstar_sea) {
  using jules_host::planet_constants_mod::cp;
  using jules_host::water_constants_mod::tfs;
  using csigma::sbcon;
  using jules_sea_seaice_mod::emis_sice;
  using jules_host::planet_constants_mod::ls;
  using jules_host::water_constants_mod::lf;
  (void)sice_frac;
  const double timestep = timestep_mod::timestep;
  const int t_i_length = theta_field_sizes::t_i_length;
  const int ni = theta_field_sizes::t_i_length, nj = theta_field_sizes::t_j_length;

  if (!l_correct) {
    // 6.1 Convert FTL to sensible heat flux in Watts per square metre.
    for (int j = 1; j <= nj; ++j)
      for (int i = 1; i <= ni; ++i) h_sea(i, j) = cp * h_sea(i, j);
    for (int n = 1; n <= nice_use; ++n)
      for (int j = 1; j <= nj; ++j)
        for (int i = 1; i <= ni; ++i) ftl_ice(i, j, n) = cp * ftl_ice(i, j, n);

    // Allow tstar_sea to be modified by dtstar_sea
    if (jules_sea_seaice_mod::l_use_dtstar_sea) {
      for (int j = 1; j <= nj; ++j)
        for (int i = 1; i <= ni; ++i)
          if (flandg(i, j) < 1.0) tstar_sea(i, j) = tstar_sea(i, j) + dtstar_sea(i, j);  // (via tstar_sea_old)
    }

    // Control logical l_sice_new_code: nice_use == nice == 1 follows l_tstar_sice_new (.true. when not coupled
    // to a sea-ice model), nice_use /= nice is the old code, several categories used fully the new code.
    bool l_sice_new_code = false;
    if (nice_use == 1 && nice == 1) {
      l_sice_new_code = jules_sea_seaice_mod::l_tstar_sice_new;
    } else if (nice_use != nice) {
      l_sice_new_code = false;
    } else if (nice > 1) {
      l_sice_new_code = true;
    }
    if (!l_sice_new_code) throw std::runtime_error("jules_ssi_sf_implicit: old sea-ice temperature code not ported");

    // Store old surface temperature for sea and sea-ice (decoupled screen diagnostic)
    if (jules_surface_mod::iscrntdiag == jules_surface_mod::ip_scrndecpl2 ||
        jules_surface_mod::iscrntdiag == jules_surface_mod::ip_scrndecpl3) {
      for (int j = 1; j <= nj; ++j)
        for (int i = 1; i <= ni; ++i) tstar_ssi_old(i, j) = tstar_ssi(i, j);
    }

    for (int j = 1; j <= nj; ++j)
      for (int i = 1; i <= ni; ++i) surf_ht_flux_sice_sm(i, j) = 0.0;
    for (int n = 1; n <= nice; ++n)
      for (int j = 1; j <= nj; ++j)
        for (int i = 1; i <= ni; ++i) {
          sice_melt(i, j, n) = 0.0;
          sea_ice_htf(i, j, n) = 0.0;
        }
    // snowinc_sice(i,j,1) = 0.0 (not used outside sf_melt)
    for (int n = 1; n <= nice_use; ++n)
      for (int j = 1; j <= nj; ++j)
        for (int i = 1; i <= ni; ++i) ei_sice(i, j, n) = fqw_ice(i, j, n);
    // (sf_diag%simlt is .false.)

    // Diagnose the surface temperature for points with sea-ice: update tstar_sice_cat using dtstar_sice
    for (int n = 1; n <= nice_use; ++n)
      for (int j = 1; j <= nj; ++j)
        for (int i = 1; i <= ni; ++i)
          if (flandg(i, j) < 1.0 && ice_fract_cat_use(i, j, n) > 0)
            tstar_sice_cat(i, j, n) = tstar_sice_cat(i, j, n) + dtstar_sice(i, j, n);

    A1<double> array_one(1, ni * nj), array_one_e_six(1, ni * nj), snowdepth_dummy(1, ni * nj);
    for (int l = 1; l <= ni * nj; ++l) {
      array_one(l) = 1.0;
      array_one_e_six(l) = 1.0e6;
      snowdepth_dummy(l) = array_one_e_six(l) / jules_snow_mod::rho_snow_const;
    }
    A2<double> snowinc_sice(1, ni, 1, nj, 0.0);
    for (int n = 1; n <= nice_use; ++n) {
      V1<double> alpha1_n{&alpha1_sice(1, 1, n), 1}, ashtf_n{&ashtf_prime(1, 1, n), 1};
      V1<double> rhokh_n{&rhokh_sice(1, 1, n), 1}, ei_n{&ei_sice(1, 1, n), 1}, fqw_n{&fqw_ice(1, 1, n), 1};
      V1<double> ftl_n{&ftl_ice(1, 1, n), 1}, tstar_n{&tstar_sice_cat(1, 1, n), 1}, melt_n{&sice_melt(1, 1, n), 1};
      V1<int> idx_n{&sice_index_ncat(1, n), 1};
      V1<double> frac_n{&sice_frac_ncat(1, n), 1};
      sf_melt(ni * nj, ssi_index, idx_n, sice_pts_ncat(n), fssi_ij, alpha1_n, ashtf_n, dtrdz_charney_grid_1,
              array_one.view(), array_one.view(), rhokh_n, frac_n, timestep, r_gamma, ei_n, fqw_1, ftl_1, fqw_n, ftl_n,
              tstar_n, array_one_e_six.view(), snowdepth_dummy.view(), melt_n, V1<double>{&snowinc_sice(1, 1), 1});
      (void)sf_diag.simlt;
    }
    (void)sice_index;

    // Gridbox-mean surface temperature and net surface heat fluxes
    for (int n = 1; n <= nice_use; ++n)
      for (int j = 1; j <= nj; ++j)
        for (int i = 1; i <= ni; ++i) radnet_sice(i, j, n) = 0.0;

    if (nice_use > 1) {
      for (int n = 1; n <= nice_use; ++n)
        for (int k = 1; k <= sice_pts_ncat(n); ++k) {
          const int l = sice_index_ncat(k, n);
          const int j = (ssi_index(l) - 1) / t_i_length + 1;
          const int i = ssi_index(l) - (j - 1) * t_i_length;
          radnet_sice(i, j, n) = sw_sicat(l, n);
        }
    } else {
      // indexing over all sea-ice points
      for (int k = 1; k <= sice_pts; ++k) {
        const int l = sice_index(k);
        const int j = (ssi_index(l) - 1) / t_i_length + 1;
        const int i = ssi_index(l) - (j - 1) * t_i_length;
        radnet_sice(i, j, 1) = sw_sicat(l, 1);
      }
    }

    if (l_sice_new_code) {
      for (int j = 1; j <= nj; ++j)
        for (int i = 1; i <= ni; ++i) {
          surf_ht_flux_sice_sm(i, j) = 0.0;
          for (int n = 1; n <= nice_use; ++n) surf_ht_flux_sice(i, j, n) = 0.0;
          if (flandg(i, j) < 1.0 && ice_fract(i, j) > 0.0) {
            tstar_sice(i, j) = 0.0;
            for (int n = 1; n <= nice_use; ++n) {
              if (ice_fract_ncat(i, j, n) > 0.0) {
                tstar_sice(i, j) = tstar_sice(i, j) + (ice_fract_ncat(i, j, n) / ice_fract(i, j)) * tstar_sice_cat(i, j, n);
              } else {
                tstar_sice_cat(i, j, n) = tfs;  // copy setting in sice_htf
              }
            }
            tstar_ssi(i, j) = (1.0 - ice_fract(i, j)) * tstar_sea(i, j) + ice_fract(i, j) * tstar_sice(i, j);
            for (int n = 1; n <= nice_use; ++n) {
              if (ice_fract_cat_use(i, j, n) > 0.0) {
                radnet_sice(i, j, n) =
                    radnet_sice(i, j, n) + emis_sice * (lw_down(i, j) - sbcon * fipow(tstar_sice_cat(i, j, n), 4));
                surf_ht_flux_sice(i, j, n) =
                    radnet_sice(i, j, n) - ftl_ice(i, j, n) - ls * fqw_ice(i, j, n) - lf * sice_melt(i, j, n);
                surf_ht_flux_sice_sm(i, j) =
                    surf_ht_flux_sice_sm(i, j) + (ice_fract_cat_use(i, j, n) / ice_fract(i, j)) * surf_ht_flux_sice(i, j, n);
              }
            }
          } else if (flandg(i, j) < 1.0) {  // non-icy ocean point
            for (int n = 1; n <= nice_use; ++n) tstar_sice_cat(i, j, n) = tfs;
            tstar_ssi(i, j) = tstar_sea(i, j);
          }
          if (nice == 1) {
            tstar_sice(i, j) = tstar_sice_cat(i, j, 1);  // Ensure these are the same at all points
          }
        }
    } else {
      throw std::runtime_error("jules_ssi_sf_implicit: old sea-ice temperature code not ported");
    }

    // Calculate sea mean diagnostics (_sm)
    for (int j = 1; j <= nj; ++j)
      for (int i = 1; i <= ni; ++i) {
        h_sea(i, j) = (1.0 - ice_fract(i, j)) * h_sea(i, j);
        e_sea(i, j) = (1.0 - ice_fract(i, j)) * e_sea(i, j);
        surf_ht_flux_sice_sm(i, j) = ice_fract(i, j) * surf_ht_flux_sice_sm(i, j);
        ei_sice_sm(i, j) = 0.0;
        for (int n = 1; n <= nice_use; ++n)
          ei_sice_sm(i, j) = ei_sice_sm(i, j) + ice_fract_cat_use(i, j, n) * ei_sice(i, j, n);
      }
    // Surface upward longwave over sea ice, weighted by ice fraction (a diagnostic)
    if (sf_diag.l_lw_up_sice_weighted_cat)
      for (int j = 1; j <= nj; ++j)
        for (int i = 1; i <= ni; ++i)
          for (int n = 1; n <= nice_use; ++n) {
            if (ice_fract_cat_use(i, j, n) > 0.0 && flandg(i, j) < 1.0)
              sf_diag.lw_up_sice_weighted_cat(i, j, n) =
                  ice_fract_cat_use(i, j, n) *
                  (emis_sice * sbcon * fipow(tstar_sice_cat(i, j, n), 4) + (1.0 - emis_sice) * lw_down(i, j));
            else
              sf_diag.lw_up_sice_weighted_cat(i, j, n) = 0.0;
          }
    // (the optional sea-ice diagnostics sf_diag%l_ftl_ice_sm, l_lh_ssi, l_tstar_sice_weighted(_cat),
    //  l_ice_present(_cat), l_lw_up_sice_weighted are not requested)
  } else {
    // L_correct = true: 2nd stage of the scheme. sice_htf is called when l_sice_multilayers is false
    // (not coupled to a sea-ice model) or l_fix_lake_ice_temperatures (.true.).
    sice_htf(flandg, nice, di_ncat, ice_fract, ice_fract_ncat, surf_ht_flux_sice, sstfrz, ocn_cpl_point, ti, sf_diag,
             ti_gb, sea_ice_htf);

    // Convert sea and sea-ice fluxes to be fraction of grid-box
    for (int n = 1; n <= nice; ++n)
      for (int j = 1; j <= nj; ++j)
        for (int i = 1; i <= ni; ++i) sea_ice_htf(i, j, n) = ice_fract_ncat(i, j, n) * sea_ice_htf(i, j, n);
    // (sf_diag%simlt is .false.)
  }
}

}  // namespace lfric::physics
