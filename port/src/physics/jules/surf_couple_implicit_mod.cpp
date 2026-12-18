// surf_couple_implicit (JULES jules/control/shared/surf_couple_implicit_mod.f90), lsm_id = jules.
#include "physics/jules/surf_couple_implicit_mod.hpp"

#include "physics/jules/jules_griddiag_sf_implicit_jls.hpp"
#include "physics/jules/jules_grid_update_implicit_jls.hpp"
#include "physics/jules/jules_land_sf_implicit_jls.hpp"
#include "physics/jules/jules_ssi_sf_implicit_jls.hpp"
#include "physics/jules/modules/jules_sea_seaice_mod.hpp"
#include "physics/jules/modules/theta_field_sizes_mod.hpp"

namespace lfric::physics {

void surf_couple_implicit(bool l_correct, double r_gamma, int nsurft, int land_pts, int ssi_pts, int sice_pts,
                          int sea_pts, strnewsfdiag& sf_diag, SurfCoupleImplicitFields& f, ainfo_type& ainfo,
                          coastal_type& coast, jules_vars_type& jules_vars, fluxes_type& fluxes,
                          forcing_type& forcing, progs_type& progs) {
  (void)ssi_pts;
  (void)sea_pts;
  (void)jules_vars;
  const int ni = theta_field_sizes::t_i_length, nj = theta_field_sizes::t_j_length;
  const int nice = jules_sea_seaice_mod::nice, nice_use = jules_sea_seaice_mod::nice_use;

  // Workspace
  A3<double> ice_fract_cat_use(1, ni, 1, nj, 1, nice_use);
  A2<double> surf_ht_flux_sice_sm(1, ni, 1, nj), ei_sice_sm(1, ni, 1, nj), ei_land(1, ni, 1, nj),
      tstar_ssi_old(1, ni, 1, nj);

  // lsm_id = jules
  jules_grid_update_implicit(land_pts, nice_use, ainfo.surft_pts, nsurft, f.flandg, ainfo.ice_fract_ij,
                             ainfo.ice_fract_ncat_sicat, r_gamma, f.alpha1_sea, f.alpha1_sice, f.ashtf_prime,
                             f.ashtf_prime_sea, f.rhokh_sice, f.rhokh_sea, f.ctctq1, f.dqw1_1, f.dtl1_1, l_correct,
                             fluxes.fqw_sicat, fluxes.ftl_sicat, f.dtstar_sice, f.dtstar_sea, f.fqw_1, f.ftl_1,
                             fluxes.e_sea_ij, fluxes.h_sea_ij, ice_fract_cat_use, f.land);

  if (!l_correct) {
    if (land_pts > 0 && f.land)
      jules_land_sf_implicit_land(*f.land, f.flandg, r_gamma, jules_vars.dtrdz_charney_grid_1_ij, forcing.lw_down_ij,
                                  f.fqw_1, f.ftl_1, sf_diag, ei_land, coast.surf_ht_flux_land_ij, f.tstar_land);
    else
      jules_land_sf_implicit(land_pts, ei_land, coast.surf_ht_flux_land_ij);
  }

  jules_ssi_sf_implicit(nice, nice_use, f.flandg, ainfo.ice_fract_ij, ainfo.ice_fract_ncat_sicat, ice_fract_cat_use,
                        progs.di_ncat_sicat, ainfo.sstfrz_ij, forcing.lw_down_ij, l_correct, fluxes.fqw_sicat,
                        fluxes.ftl_sicat, coast.tstar_sice_sicat, coast.tstar_ssi_ij, coast.tstar_sea_ij,
                        f.radnet_sice, progs.ti_sicat, sf_diag, f.ti_gb, fluxes.sea_ice_htf_sicat,
                        fluxes.surf_ht_flux_sice, f.tstar_sice, fluxes.e_sea_ij, fluxes.h_sea_ij, fluxes.ei_sice,
                        surf_ht_flux_sice_sm, ei_sice_sm, tstar_ssi_old, fluxes.sice_melt, ainfo.ocn_cpl_point,
                        ainfo.sice_pts_ncat, sice_pts, fluxes.sw_sicat, r_gamma, f.alpha1_sice, f.ashtf_prime,
                        jules_vars.dtrdz_charney_grid_1_ij, f.rhokh_sice, f.fqw_1, f.ftl_1, f.dtstar_sice,
                        ainfo.ssi_index, ainfo.sice_index, ainfo.sice_index_ncat, ainfo.fssi_ij, ainfo.sice_frac,
                        ainfo.sice_frac_ncat, f.dtstar_sea);

  ScreenTqLand scr;
  if (land_pts > 0 && f.land) {
    LandState& L = *f.land;
    scr = ScreenTqLand{L.land_index, L.surft_index, L.surft_pts, L.frac_surft, L.resft, L.chr1p5m,
                       L.tstar_surft, L.z0h_surft, L.z0m_surft, L.tstar_surft_old, L.tscrndcl_surft};
  }
  jules_griddiag_sf_implicit(land_pts, nsurft, nice_use, f.flandg, ainfo.ice_fract_ij, ice_fract_cat_use,
                             forcing.qw_1_ij, forcing.tl_1_ij, f.rhokh, ainfo.z1_tq_ij, f.z0hssi, f.z0mssi,
                             f.chr1p5m_sice, f.ctctq1, f.dqw1_1, f.dtl1_1, l_correct, coast.tstar_sice_sicat,
                             coast.tstar_ssi_ij, coast.tstar_sea_ij, f.fqw_1, coast.surf_ht_flux_land_ij,
                             surf_ht_flux_sice_sm, ei_land, ei_sice_sm, f.tstar_land, f.ftl_1, f.olr,
                             f.tscrndcl_ssi, f.tstbtrans, sf_diag, fluxes.surf_ht_flux_ij, fluxes.tstar_ij,
                             fluxes.ei_ij, f.rhokh_mix, forcing.pstar_ij, f.rho1, f.f3_at_p, f.u_s, tstar_ssi_old, land_pts > 0 && f.land ? &scr : nullptr,
                             land_pts > 0 && f.land ? V2<double>(f.land->emis_surft) : V2<double>{});
}

}  // namespace lfric::physics
