// jules_ssi_sf_implicit (JULES jules/science/surface/jules_ssi_sf_implicit.jls.f90).
#include "physics/jules/jules_ssi_sf_implicit_jls.hpp"

#include <stdexcept>

#include "physics/jules/modules/jules_sea_seaice_mod.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/theta_field_sizes_mod.hpp"
#include "physics/jules/sice_htf_jls.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/um/modules/water_constants_mod.hpp"

namespace lfric::physics {

void jules_ssi_sf_implicit(int nice, int nice_use, V2<double> flandg, V2<double> ice_fract, V3<double> ice_fract_ncat,
                           V3<double> ice_fract_cat_use, V3<double> di_ncat, V2<double> sstfrz, V2<double> lw_down,
                           bool l_correct, V3<double> fqw_ice, V3<double> ftl_ice, V3<double> tstar_sice_cat,
                           V2<double> tstar_ssi, V2<double> tstar_sea, V3<double> radnet_sice, V3<double> ti,
                           strnewsfdiag& sf_diag, V2<double> ti_gb, V3<double> sea_ice_htf,
                           V3<double> surf_ht_flux_sice, V2<double> tstar_sice, V2<double> e_sea, V2<double> h_sea,
                           V3<double> ei_sice, V2<double> surf_ht_flux_sice_sm, V2<double> ei_sice_sm,
                           V2<double> tstar_ssi_old, V3<double> sice_melt, V2<int> ocn_cpl_point,
                           V1<int> sice_pts_ncat, int sice_pts, V2<double> sw_sicat) {
  using planet_constants_mod::cp;
  using water_constants_mod::tfs;
  (void)lw_down;
  (void)sw_sicat;
  const int ni = theta_field_sizes::t_i_length, nj = theta_field_sizes::t_j_length;

  if (!l_correct) {
    // 6.1 Convert FTL to sensible heat flux in Watts per square metre.
    for (int j = 1; j <= nj; ++j)
      for (int i = 1; i <= ni; ++i) h_sea(i, j) = cp * h_sea(i, j);
    for (int n = 1; n <= nice_use; ++n)
      for (int j = 1; j <= nj; ++j)
        for (int i = 1; i <= ni; ++i) ftl_ice(i, j, n) = cp * ftl_ice(i, j, n);

    // Allow tstar_sea to be modified by dtstar_sea
    if (jules_sea_seaice_mod::l_use_dtstar_sea)
      throw std::runtime_error("jules_ssi_sf_implicit: l_use_dtstar_sea not ported");

    // Control logical l_sice_new_code: nice_use == nice == 1 follows l_tstar_sice_new
    // (.true. when not coupled to a sea-ice model); other combinations are not ported.
    if (nice_use != 1 || nice != 1) throw std::runtime_error("jules_ssi_sf_implicit: nice_use /= 1 not ported");
    const bool l_sice_new_code = true;  // l_tstar_sice_new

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
            throw std::runtime_error("jules_ssi_sf_implicit: sea ice not ported");

    // sf_melt on each category: no sea-ice points (sice_pts_ncat(n) = 0), so nothing to do
    for (int n = 1; n <= nice_use; ++n)
      if (sice_pts_ncat(n) > 0) throw std::runtime_error("jules_ssi_sf_implicit: sea ice not ported");

    // (water tracers are off)

    // Gridbox-mean surface temperature and net surface heat fluxes
    for (int n = 1; n <= nice_use; ++n)
      for (int j = 1; j <= nj; ++j)
        for (int i = 1; i <= ni; ++i) radnet_sice(i, j, n) = 0.0;

    // nice_use = 1: indexing over all sea-ice points
    if (sice_pts > 0) throw std::runtime_error("jules_ssi_sf_implicit: sea ice not ported");

    if (l_sice_new_code) {
      for (int j = 1; j <= nj; ++j)
        for (int i = 1; i <= ni; ++i) {
          surf_ht_flux_sice_sm(i, j) = 0.0;
          for (int n = 1; n <= nice_use; ++n) surf_ht_flux_sice(i, j, n) = 0.0;
          if (flandg(i, j) < 1.0 && ice_fract(i, j) > 0.0) {
            throw std::runtime_error("jules_ssi_sf_implicit: sea ice not ported");
          } else if (flandg(i, j) < 1.0) {  // non-icy ocean point
            for (int n = 1; n <= nice_use; ++n) tstar_sice_cat(i, j, n) = tfs;
            tstar_ssi(i, j) = tstar_sea(i, j);
          }
          if (nice == 1) {
            tstar_sice(i, j) = tstar_sice_cat(i, j, 1);  // Ensure these are the same at all points
          }
        }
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
    // (the optional sea-ice diagnostics sf_diag%l_ftl_ice_sm, l_lh_ssi, l_tstar_sice_weighted(_cat),
    //  l_ice_present(_cat), l_lw_up_sice_weighted(_cat) are not requested)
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
