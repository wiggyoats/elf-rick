// surf_couple_explicit (JULES jules/control/shared/surf_couple_explicit_mod.f90), lsm_id = jules.
#include "physics/jules/surf_couple_explicit_mod.hpp"

#include <stdexcept>

#include "physics/jules/jules_griddiag_sf_explicit_jls.hpp"
#include "physics/jules/jules_gridinit_sf_explicit_jls.hpp"
#include "physics/jules/jules_land_sf_explicit_jls.hpp"
#include "physics/jules/jules_ssi_sf_explicit_jls.hpp"
#include "physics/jules/modules/jules_sea_seaice_mod.hpp"
#include "physics/jules/modules/theta_field_sizes_mod.hpp"
#include "physics/um/modules/gen_phys_inputs_mod.hpp"

namespace lfric::physics {

void surf_couple_explicit(int land_pts, int nice_use, int ssi_pts, int sea_pts, bool l_spec_z0,
                          strnewsfdiag& sf_diag, SurfCoupleExplicitFields& f, ainfo_type& ainfo, coastal_type& coast,
                          jules_vars_type& jules_vars, fluxes_type& fluxes, forcing_type& forcing,
                          progs_type& progs) {
  const int t_i_length = theta_field_sizes::t_i_length;
  const int t_j_length = theta_field_sizes::t_j_length;
  A2<double> cd_ssi_ij(1, t_i_length, 1, t_j_length), ch_ssi_ij(1, t_i_length, 1, t_j_length),
      rhokh_1_sice_ij(1, t_i_length, 1, t_j_length), rib_sea_ij(1, t_i_length, 1, t_j_length),
      z0h_sea_ij(1, t_i_length, 1, t_j_length), cd_land_ij(1, t_i_length, 1, t_j_length),
      ch_land_ij(1, t_i_length, 1, t_j_length), ice_fract_ij(1, t_i_length, 1, t_j_length),
      rhostar_land(1, t_i_length, 1, t_j_length), rhostar_ssi(1, t_i_length, 1, t_j_length),
      flandg_tmp(1, t_i_length, 1, t_j_length);
  A3<double> rib_ice_ij(1, t_i_length, 1, t_j_length, 1, nice_use), z0m_ice_ij(1, t_i_length, 1, t_j_length, 1, nice_use),
      z0h_ice_ij(1, t_i_length, 1, t_j_length, 1, nice_use);

  // lsm_id = jules
  jules_gridinit_sf_explicit(f.flandg, forcing.pstar_ij, fluxes.tstar_ij, jules_vars.u_1_p_ij, jules_vars.v_1_p_ij,
                             jules_vars.u_0_p_ij, jules_vars.v_0_p_ij, sf_diag, f.fqw_1, f.ftl_1, f.flandfac,
                             f.fseafac, f.cdr10m, f.t1_sd, f.q1_sd, f.rhostar, f.vshr, coast.vshr_land_ij,
                             coast.vshr_ssi_ij, coast.mapi, coast.mapj, coast.stencil_i, coast.stencil_j, coast.flandg_all, coast.u_1_all,
                             coast.v_1_all, coast.u_0_all, coast.v_0_all);

  for (int i = 1; i <= t_i_length; ++i)
    for (int j = 1; j <= t_j_length; ++j) {
      rhostar_land(i, j) = f.rhostar(i, j);
      rhostar_ssi(i, j) = f.rhostar(i, j);
    }

  for (int j = 1; j <= t_j_length; ++j)
    for (int i = 1; i <= t_i_length; ++i) flandg_tmp(i, j) = f.flandg(i, j);

  bool l_cdr10m_snow;
  if (land_pts > 0) {
    l_cdr10m_snow = jules_land_sf_explicit_land(
        *f.land, sf_diag, f.bq_1, f.bt_1, ainfo.z1_uv_ij, f.z1_uv_top, ainfo.z1_tq_ij, f.z1_tq_top, forcing.qw_1_ij,
        forcing.tl_1_ij, f.flandg, f.charnock_w, forcing.pstar_ij, forcing.lw_down_ij, jules_vars.zh, f.ddmfx,
        rhostar_land, f.fqw_1, f.ftl_1, f.t1_sd, f.q1_sd, f.vshr, coast.vshr_land_ij, f.rhokm_land, f.cdr10m,
        cd_land_ij, ch_land_ij, f.photosynth_act_rad, jules_vars.z_land_ij);
  } else {
    l_cdr10m_snow = jules_land_sf_explicit(land_pts, sf_diag, f.rhokm_land, cd_land_ij, ch_land_ij);
  }

  jules_ssi_sf_explicit(nice_use, nice_use, f.bq_1, f.bt_1, ainfo.z1_uv_ij, f.z1_uv_top, ainfo.z1_tq_ij, f.z1_tq_top,
                        forcing.qw_1_ij, forcing.tl_1_ij, flandg_tmp, ainfo.ice_fract_ncat_sicat,
                        progs.k_sice_sicat, f.charnock_w, forcing.pstar_ij, forcing.lw_down_ij, jules_vars.zh,
                        f.ddmfx, gen_phys_inputs_mod::l_mr_physics, progs.ti_sicat, ainfo.ti_cat_sicat,
                        coast.tstar_sea_ij, coast.tstar_sice_sicat, jules_vars.z_land_ij, l_spec_z0, f.z0m_scm, f.z0h_scm,
                        l_cdr10m_snow, sf_diag, progs.z0msea_ij, rhostar_ssi, f.fqw_1,
                        f.ftl_1, f.t1_sd, f.q1_sd, f.cdr10m, f.recip_l_mo_sea, f.radnet_sice, f.rhokm_ssi,
                        f.alpha1_sea, f.alpha1_sice, f.ashtf_prime, f.ashtf_prime_sea, fluxes.fqw_sicat,
                        fluxes.ftl_sicat, f.rhokh_sice, f.rhokh_sea, f.dtstar_sea, f.dtstar_sice,
                        f.chr1p5m_sice, coast.vshr_ssi_ij, cd_ssi_ij, ch_ssi_ij, rhokh_1_sice_ij, rib_sea_ij,
                        z0h_sea_ij, rib_ice_ij, z0m_ice_ij, z0h_ice_ij, ice_fract_ij, ainfo.ssi_index,
                        ainfo.sea_index, ainfo.fssi_ij, ainfo.sea_frac, ainfo.sice_index_ncat,
                        ainfo.sice_frac_ncat, ainfo.sice_pts_ncat, ssi_pts, sea_pts, fluxes.sw_sicat,
                        fluxes.sw_sea);

  jules_griddiag_sf_explicit(land_pts, nice_use, f.bq_1, f.bt_1, flandg_tmp, rhostar_land, rhostar_ssi,
                             jules_vars.zh, progs.z0msea_ij, f.fqw_1, f.ftl_1, f.rhokm_land, f.rhokm_ssi,
                             coast.vshr_land_ij, coast.vshr_ssi_ij, cd_ssi_ij, cd_land_ij, rib_sea_ij, rib_ice_ij,
                             z0m_ice_ij, z0h_ice_ij, z0h_sea_ij, ice_fract_ij, rhokh_1_sice_ij, f.rhokh_sice, f.rhokh_sea,
                             ainfo.ssi_index, ainfo.sice_index_ncat, ainfo.sice_frac_ncat, ainfo.sice_pts_ncat,
                             sf_diag, f.rhostar,
                             f.rhokm_1, f.rib, f.fb_surf, f.u_s, jules_vars.blendht, f.rhokh,
                             jules_vars.h_blend_orog_ij, f.z0hssi, f.z0mssi, jules_vars.z0m_eff_ij, land_pts > 0 ? f.land : nullptr,
                             f.cdr10m);
}

}  // namespace lfric::physics
