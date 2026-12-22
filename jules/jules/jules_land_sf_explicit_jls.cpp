// jules_land_sf_explicit (JULES jules/science/surface/jules_land_sf_explicit_jls.f90), land_pts = 0.
#include "jules/jules_land_sf_explicit_jls.hpp"
#include "jules/urbanz0_jls.hpp"

#include <stdexcept>

#include "jules/modules/jules_science_fixes_mod.hpp"
#include "jules/modules/jules_snow_mod.hpp"
#include "jules/modules/theta_field_sizes_mod.hpp"

namespace lfric::physics {

bool jules_land_sf_explicit(int land_pts, strnewsfdiag& sf_diag, V2<double> rhokm_land, V2<double> cd_land,
                            V2<double> ch_land) {
  const int t_i_length = theta_field_sizes::t_i_length;
  const int t_j_length = theta_field_sizes::t_j_length;
  if (land_pts > 0) throw std::runtime_error("jules_land_sf_explicit: land points not ported");
  if (sf_diag.l_tau_1 || sf_diag.l_tau_surft || sf_diag.l_ra || sf_diag.su10 || sf_diag.sv10 || sf_diag.st1p5 ||
      sf_diag.sq1p5 || sf_diag.l_et_stom || sf_diag.l_et_stom_surft)
    throw std::runtime_error("jules_land_sf_explicit: land diagnostics not ported");

  for (int j = 1; j <= t_j_length; ++j)
    for (int i = 1; i <= t_i_length; ++i) {
      rhokm_land(i, j) = 0.0;
      cd_land(i, j) = 0.0;
      ch_land(i, j) = 0.0;
    }

  // Everything else on the land tiles loops over land points or over surft_pts(n) = 0 (tilepts).
  // The sfl_int / stdev1 calls for each tile have no points, so they change nothing.

  // l_fix_wind_snow: snow-unloading tiles make cdr10m (the 10 m exchange) a requested diagnostic
  bool l_cdr10m_snow = false;
  if (jules_science_fixes_mod::l_fix_wind_snow) {
    const auto& cansnowtile = jules_snow_mod::cansnowtile;
    const auto& unload_rate_u = jules_snow_mod::unload_rate_u;
    for (std::size_t n = 0; n < cansnowtile.size() && n < unload_rate_u.size(); ++n)
      if (cansnowtile[n] && unload_rate_u[n] != 0.0) l_cdr10m_snow = true;
  }

  if (sf_diag.suv10m_n) {
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i) {
        sf_diag.cdr10m_n(i, j) = 0.0;
        sf_diag.cd10m_n(i, j) = 0.0;
      }
  }
  return l_cdr10m_snow;
}

}  // namespace lfric::physics

// ---------------------------------------------------------------------------------------------
// Land points.
#include <cmath>
#include <cstdio>
#include <cstdlib>

#include "support/fortran.hpp"
#include "jules/calc_air_dens_jls_mod.hpp"
#include "jules/elevate.hpp"
#include "jules/fcdch.hpp"
#include "jules/heat_con_jls_mod.hpp"
#include "jules/modules/csigma_mod.hpp"
#include "jules/modules/jules_sea_seaice_mod.hpp"
#include "jules/modules/jules_surface_mod.hpp"
#include "jules/modules/jules_surface_types_mod.hpp"
#include "jules/modules/jules_urban_mod.hpp"
#include "jules/modules/jules_vegetation_mod.hpp"
#include "jules/modules/jules_soil_mod.hpp"
#include "jules/physiol_jls.hpp"
#include "jules/modules/pftparm_mod.hpp"
#include "jules/physiol_util.hpp"
#include "jules/sf_flux_mod.hpp"
#include "jules/sf_resist_jls.hpp"
#include "jules/sf_rib.hpp"
#include "jules/sfl_int_mod.hpp"
#include "jules/snowtherm_mod.hpp"
#include "jules/stdev1.hpp"
#include "jules/host/gen_phys_inputs_mod.hpp"
#include "jules/host/planet_constants_mod.hpp"
#include "jules/host/timestep_mod.hpp"
#include "jules/host/water_constants_mod.hpp"
#include "jules/host/qsat_mod.hpp"

namespace lfric::physics {

namespace {
template <class T>
V1<T> icol(A2<T>& a, int k) {
  return V1<T>{&a(1, k), 1};
}
}  // namespace

bool jules_land_sf_explicit_land(
    LandState& L, strnewsfdiag& sf_diag, V2<double> bq_1, V2<double> bt_1, V2<double> z1_uv, V2<double> z1_uv_top,
    V2<double> z1_tq, V2<double> z1_tq_top, V2<double> qw_1, V2<double> tl_1, V2<double> flandg,
    V2<double> charnock_w, V2<double> pstar, V2<double> lw_down, V2<double> zh, V2<double> ddmfx,
    V2<double> rhostar, V2<double> fqw_1, V2<double> ftl_1, V2<double> t1_sd, V2<double> q1_sd, V2<double> vshr,
    V2<double> vshr_land, V2<double> rhokm_land, V2<double> cdr10m, V2<double> cd_land, V2<double> ch_land,
    V2<double> photosynth_act_rad, V2<double> z_land) {
  using csigma::sbcon;
  using jules_host::planet_constants_mod::cp;
  using jules_host::planet_constants_mod::c_virtual;
  using jules_host::planet_constants_mod::r;
  using jules_host::planet_constants_mod::vkman;
  using jules_host::water_constants_mod::lc;
  using jules_host::planet_constants_mod::ls;
  using jules_host::water_constants_mod::tm;
  const int t_i_length = theta_field_sizes::t_i_length;
  const int t_j_length = theta_field_sizes::t_j_length;
  const int land_pts = L.land_pts, nsurft = L.nsurft, npft = L.npft, nsmax = L.nsmax;
  const double timestep = timestep_mod::timestep;
  if (sf_diag.l_tau_1 || sf_diag.l_tau_surft || sf_diag.l_ra || sf_diag.su10 || sf_diag.sv10 || sf_diag.st1p5 ||
      sf_diag.sq1p5 || sf_diag.l_et_stom || sf_diag.l_et_stom_surft)
    throw std::runtime_error("jules_land_sf_explicit: land diagnostics not ported");
  if (jules_surface_mod::l_flake_model) throw std::runtime_error("jules_land_sf_explicit: l_flake_model not ported");
  if (jules_surface_mod::formdrag == jules_surface_mod::effective_z0)
    throw std::runtime_error("jules_land_sf_explicit: formdrag = effective_z0 not ported");
  if (jules_science_fixes_mod::ctile_orog_fix != jules_science_fixes_mod::correct_sea_only)
    throw std::runtime_error("jules_land_sf_explicit: ctile_orog_fix not ported");
  if (jules_science_fixes_mod::i_fix_neg_snow != jules_science_fixes_mod::ip_fix_neg_snow_none)
    throw std::runtime_error("jules_land_sf_explicit: i_fix_neg_snow not ported");

  auto LN = [&](auto& a) -> A2<double>& { return a; };
  (void)LN;
  const int one = 1;
  (void)one;

  A2<double> array_zero(1, t_i_length * t_j_length, 1, 1, 0.0);
  for (int j = 1; j <= t_j_length; ++j)
    for (int i = 1; i <= t_i_length; ++i) {
      rhokm_land(i, j) = 0.0;
      cd_land(i, j) = 0.0;
      ch_land(i, j) = 0.0;
    }

  A2<double> rib_surft(1, land_pts, 1, nsurft, 0.0),
      radnet_surft(1, land_pts, 1, nsurft, 0.0), scaling_urban(1, land_pts, 1, nsurft, 1.0),
      zdt_surft(1, land_pts, 1, nsurft, 0.0), db_surft(1, land_pts, 1, nsurft, 0.0),
      rhokh_can(1, land_pts, 1, nsurft, 0.0), snowdep_surft(1, land_pts, 1, nsurft);
  A2<double>& u_s_std_surft = L.u_s_std_surft;
  for (int n = 1; n <= nsurft; ++n)
    for (int l = 1; l <= land_pts; ++l) {
      u_s_std_surft(l, n) = 0.0;
      L.ftl_surft(l, n) = 0.0;
      L.fqw_surft(l, n) = 0.0;
      L.z0m_surft(l, n) = 0.0;
      L.chr1p5m(l, n) = 0.0;
      L.resfs(l, n) = 0.0;
      L.alpha1(l, n) = 0.0;
      snowdep_surft(l, n) = L.snowdepth_surft(l, n);
    }

  // tilepts, anthropogenic heat (l_anthrop_heat_src is off: anthrop_heat_surft stays 0), non_irrig_frac
  // (irrig_option /= tile_based_irrigation)

  // physiol
  A2<double> gcan_snow(1, land_pts, 1, nsurft), gc_stom_surft(1, land_pts, 1, nsurft);
  A1<double> non_irrig_frac(1, land_pts, 1.0);
  physiol(land_pts, L.land_index, L.sm_levels, nsurft, L.nsoilt, L.dim_cslayer, L.surft_pts, L.surft_index,
          L.dim_cs1, L.co2_mmr, false, jules_vegetation_mod::can_model, L.cs_pool_soilt, L.frac_surft, non_irrig_frac,
          L.canht_pft, photosynth_act_rad, L.lai_pft, pstar, qw_1, L.sthu_soilt, L.sthf_soilt, L.t_soil_soilt,
          L.tstar_surft, L.smvccl_soilt, L.smvcst_soilt, L.smvcwt_soilt, vshr, L.z0_surft, z1_uv, L.o3_gb,
          L.canhc_surft, L.vfrac_surft, L.emis_surft, L.l_emis_surft_set, L.emis_soil, L.flake, L.g_leaf_pft, L.gs_gb,
          L.gc_surft, gc_stom_surft, L.gc_corr, L.gpp_gb, L.gpp_pft, L.npp_gb, L.npp_pft, L.resp_p_gb, L.resp_p_pft,
          L.resp_s_soilt, L.resp_l_pft, L.resp_r_pft, L.resp_w_pft, L.n_leaf_pft, L.n_root_pft, L.n_stem_pft,
          L.lai_bal_pft, L.smc_soilt, L.wt_ext_surft, L.fsmc_pft, L.albsoil_soilt, L.cosz_ij,
          jules_vegetation_mod::can_rad_mod, jules_vegetation_mod::ilayers, L.flux_o3_pft, L.fo3_pft, sf_diag,
          L.non_lake_frac, L.f_nsc_pft, L.growth_sug_gb, L.growth_sug_pft, L.psi_root_zone_pft, L.lwp_c_pft,
          L.urban_emisr_gb, L.urban_emisw_gb, L.urban_hwr_gb, L.isoprene_gb, L.isoprene_pft, L.terpene_gb,
          L.terpene_pft, L.methanol_gb, L.methanol_pft, L.acetone_gb, L.acetone_pft, L.fapar_diag_pft,
          L.apar_diag_pft, L.apar_diag_gb, L.smc_irr_soilt, L.bexp_soilt, L.sathh_soilt, L.l_soil_point.view(),
          L.diff_frac, L.albobs_scaling_surft);

  // i_fix_neg_snow none: canopy snow conductance
  if (jules_vegetation_mod::can_model == 4) {
    for (int n = 1; n <= npft; ++n) {
      if (n <= int(jules_snow_mod::cansnowtile.size()) && jules_snow_mod::cansnowtile[n - 1]) {
        for (int k = 1; k <= L.surft_pts(n); ++k) {
          const int l = L.surft_index(k, n);
          if (L.snow_surft(l, n) > 0.0) {
            const int j = (L.land_index(l) - 1) / t_i_length + 1;
            const int i = L.land_index(l) - (j - 1) * t_i_length;
            L.gc_surft(l, n) = 0.06 * frpow(L.snow_surft(l, n), 0.6) * frpow(L.catch_snow_surft(l, n), 0.4) * 2.06e-5 *
                               frpow(tm / L.tstar_surft(l, n), 1.75) * (1.79 + 3 * std::sqrt(vshr_land(i, j))) /
                               (2 * jules_host::water_constants_mod::rho_ice * fipow(5.0e-4, 2));
          }
        }
      }
    }
  }
  // (l_triffid / phenology accumulations and the 4-pool soil respiration are off)

  A2<double> tile_frac(1, land_pts, 1, nsurft);
  for (int n = 1; n <= L.ntype; ++n)
    for (int l = 1; l <= land_pts; ++l) tile_frac(l, n) = L.frac_surft(l, n);

  // soil and snow thermal conductivity
  A2<double> hcons_snow(1, land_pts, 1, nsurft);
  {
    A1<double> hcon1(1, land_pts);
    (void)hcon1;
    V1<double> hcon{&L.hcon_soilt(1, 1, 1), 1}, sthu{&L.sthu_soilt(1, 1, 1), 1}, sthf{&L.sthf_soilt(1, 1, 1), 1},
        vsat{&L.smvcst_soilt(1, 1, 1), 1};
    heat_con(land_pts, hcon, sthu, sthf, vsat, L.hcons_soilt);
    if (nsmax > 0) {
      A2<double> ds_tmp(1, land_pts, 1, nsmax), sice_tmp(1, land_pts, 1, nsmax), sliq_tmp(1, land_pts, 1, nsmax),
          csnow(1, land_pts, 1, nsmax), ksnow(1, land_pts, 1, nsmax);
      for (int n = 1; n <= nsurft; ++n) {
        for (int k = 1; k <= nsmax; ++k)
          for (int l = 1; l <= land_pts; ++l) {
            ds_tmp(l, k) = L.ds_surft(l, n, k);
            sice_tmp(l, k) = L.sice_surft(l, n, k);
            sliq_tmp(l, k) = L.sliq_surft(l, n, k);
          }
        snowtherm(land_pts, L.surft_pts(n), icol(L.nsnow_surft, n), icol(L.surft_index, n), ds_tmp, sice_tmp,
                  sliq_tmp, csnow, ksnow);
        for (int l = 1; l <= land_pts; ++l) hcons_snow(l, n) = ksnow(l, 1);
      }
    }
  }

  // net radiation (with the skyview factor when l_skyview)
  for (int n = 1; n <= nsurft; ++n)
    for (int k = 1; k <= L.surft_pts(n); ++k) {
      const int l = L.surft_index(k, n);
      const int j = (L.land_index(l) - 1) / t_i_length + 1;
      const int i = L.land_index(l) - (j - 1) * t_i_length;
      if (L.l_skyview)
        radnet_surft(l, n) = L.sw_surft(l, n) + L.emis_surft(l, n) * L.sky(i, j) *
                                                    (lw_down(i, j) - sbcon * fipow(L.tstar_surft(l, n), 4));
      else
        radnet_surft(l, n) = L.sw_surft(l, n) + L.emis_surft(l, n) * (lw_down(i, j) - sbcon * fipow(L.tstar_surft(l, n), 4));
    }

  // snow depth on canopy-snow tiles
  for (int n = 1; n <= nsurft; ++n)
    if (jules_vegetation_mod::can_model == 4 && n <= int(jules_snow_mod::cansnowtile.size()) &&
        jules_snow_mod::cansnowtile[n - 1] && jules_snow_mod::l_snowdep_surf)
      for (int l = 1; l <= land_pts; ++l) snowdep_surft(l, n) = L.snow_surft(l, n) / jules_snow_mod::rho_snow_const;

  // elevation
  A2<double> t_elev(1, land_pts, 1, nsurft), q_elev(1, land_pts, 1, nsurft);
  B1 l_elev_abs(nsurft, false);
  elevate(land_pts, nsurft, L.surft_pts, L.land_index, L.surft_index, tl_1, qw_1, pstar, L.surf_hgt_surft,
          l_elev_abs.view(), z_land, t_elev, q_elev);
  A1<double> pstar_land(1, land_pts);
  for (int l = 1; l <= land_pts; ++l) {
    const int j = (L.land_index(l) - 1) / t_i_length + 1;
    const int i = L.land_index(l) - (j - 1) * t_i_length;
    pstar_land(l) = pstar(i, j);
  }
  A2<double> qstar_surft(1, land_pts, 1, nsurft), qs1_elev(1, land_pts, 1, nsurft);
  if (gen_phys_inputs_mod::l_mr_physics) {
    for (int n = 1; n <= nsurft; ++n) {
      qsat_mix(&qstar_surft(1, n), &L.tstar_surft(1, n), pstar_land.v.data(), land_pts);
      qsat_mix(&qs1_elev(1, n), &t_elev(1, n), pstar_land.v.data(), land_pts);
    }
  } else {
    for (int n = 1; n <= nsurft; ++n) {
      qsat(&qstar_surft(1, n), &L.tstar_surft(1, n), pstar_land.v.data(), land_pts);
      qsat(&qs1_elev(1, n), &t_elev(1, n), pstar_land.v.data(), land_pts);
    }
  }
  for (int n = 1; n <= nsurft; ++n)
    for (int k = 1; k <= L.surft_pts(n); ++k) {
      const int l = L.surft_index(k, n);
      const double d_t = L.tstar_surft(l, n) - t_elev(l, n);
      if (d_t > 0.05 || d_t < -0.05) {
        L.alpha1(l, n) = (qstar_surft(l, n) - qs1_elev(l, n)) / d_t;
      } else if (t_elev(l, n) > tm) {
        L.alpha1(l, n) = jules_host::planet_constants_mod::repsilon * lc * qs1_elev(l, n) * (1.0 + c_virtual * qs1_elev(l, n)) /
                         (r * t_elev(l, n) * t_elev(l, n));
      } else {
        L.alpha1(l, n) = jules_host::planet_constants_mod::repsilon * ls * qs1_elev(l, n) * (1.0 + c_virtual * qs1_elev(l, n)) /
                         (r * t_elev(l, n) * t_elev(l, n));
      }
    }
  A2<double> rhostar_mom(1, t_i_length, 1, t_j_length);
  for (int j = 1; j <= t_j_length; ++j)
    for (int i = 1; i <= t_i_length; ++i) rhostar_mom(i, j) = rhostar(i, j);
  if (jules_science_fixes_mod::l_accurate_rho) calc_air_dens(gen_phys_inputs_mod::l_mr_physics, qw_1, rhostar, rhostar_mom);

  if (jules_urban_mod::l_moruses_storage) {
    const int n = jules_surface_types_mod::urban_canyon;
    for (int l = 1; l <= land_pts; ++l)
      if (L.frac_surft(l, n) > 0.0)
        scaling_urban(l, n) = (L.frac_surft(l, n) + L.frac_surft(l, jules_surface_types_mod::urban_roof)) / L.frac_surft(l, n);
  }
  // (l_flake_model and l_elev_lw_down are off)
  A2<double> tsurf(1, land_pts, 1, nsurft), dzsurf(1, land_pts, 1, nsurft), canhc_surf(1, land_pts, 1, nsurft),
      hcons_surf(1, land_pts, 1, nsurft), ashtf_surft(1, land_pts, 1, nsurft);
  for (int n = 1; n <= nsurft; ++n)
    for (int l = 1; l <= land_pts; ++l) {
      const int j = (L.land_index(l) - 1) / t_i_length + 1;
      const int i = L.land_index(l) - (j - 1) * t_i_length;
      if (jules_surface_mod::l_elev_land_ice && L.l_lice_point(l)) {
        throw std::runtime_error("jules_land_sf_explicit: l_elev_land_ice not ported");
      } else {
        tsurf(l, n) = L.t_soil_soilt(l, 1, 1) + t_elev(l, n) - tl_1(i, j);
        dzsurf(l, n) = jules_soil_mod::dzsoil[0];
        hcons_surf(l, n) = L.hcons_soilt(l);
        canhc_surf(l, n) = L.canhc_surft(l, n);
      }
      if (nsmax > 0 && L.nsnow_surft(l, n) > 0) {
        tsurf(l, n) = L.tsnow_surft(l, n, 1);
        dzsurf(l, n) = L.ds_surft(l, n, 1);
        hcons_surf(l, n) = hcons_snow(l, n);
        if (!(n <= int(jules_snow_mod::cansnowtile.size()) && jules_snow_mod::cansnowtile[n - 1]) &&
            jules_snow_mod::l_snow_nocan_hc)
          canhc_surf(l, n) = 0.0;
      }
      if (jules_urban_mod::l_moruses_storage && n == jules_surface_types_mod::urban_roof) {
        if (jules_science_fixes_mod::l_fix_moruses_roof_rad_coupling) {
          if (L.vfrac_surft(l, n) == 0.0) hcons_surf(l, n) = 0.0;
        } else {
          hcons_surf(l, n) = 0.0;
        }
      }
      ashtf_surft(l, n) = 2.0 * hcons_surf(l, n) / dzsurf(l, n);
      ashtf_surft(l, n) = ashtf_surft(l, n) * scaling_urban(l, n);
      if (L.snowdepth_surft(l, n) > 0.0 && L.l_soil_point(l) && L.nsnow_surft(l, n) == 0 &&
          jules_urban_mod::l_moruses_storage && n == jules_surface_types_mod::urban_roof) {
        ashtf_surft(l, n) = 0.0;
      } else if (L.snowdepth_surft(l, n) > 0.0 && L.l_soil_point(l) && L.nsnow_surft(l, n) == 0) {
        const double ds_ratio = 2.0 * L.snowdepth_surft(l, n) / dzsurf(l, n);
        if (ds_ratio <= 1.0) {
          ashtf_surft(l, n) = ashtf_surft(l, n) / (1.0 + ds_ratio * (hcons_surf(l, n) / jules_snow_mod::snow_hcon - 1.0));
        } else {
          ashtf_surft(l, n) = ashtf_surft(l, n) * jules_snow_mod::snow_hcon / hcons_surf(l, n);
        }
      }
    }

  // roughness lengths (l_aggregate off)
  const bool moruses_rough = jules_urban_mod::l_moruses_rough;
  for (int n = 1; n <= nsurft; ++n) {
    if (moruses_rough && (n == jules_surface_types_mod::urban_canyon || n == jules_surface_types_mod::urban_roof))
      continue;
    for (int k = 1; k <= L.surft_pts(n); ++k) {
      const int l = L.surft_index(k, n);
      if (L.snow_surft(l, n) > 0.0 && L.l_soil_point(l)) {
        const double z0 = L.z0_surft(l, n) - 0.1 * snowdep_surft(l, n);
        const double zeta1 = fmin2(5.0e-4, L.z0_surft(l, n));
        L.z0m_surft(l, n) = fmax2(zeta1, z0);
      } else {
        L.z0m_surft(l, n) = L.z0_surft(l, n);
      }
      L.z0h_surft(l, n) = L.z0h_z0m[n - 1] * L.z0m_surft(l, n);
    }
  }
  if (moruses_rough) {
    const int n = jules_surface_types_mod::urban_canyon;
    const int nr = jules_surface_types_mod::urban_roof;
    for (int k = 1; k <= L.surft_pts(n); ++k) {
      const int l = L.surft_index(k, n);
      L.z0m_surft(l, n) = L.z0_surft(l, n);
      L.z0m_surft(l, nr) = L.z0_surft(l, nr);
      const int j = (L.land_index(l) - 1) / t_i_length + 1;
      const int i = L.land_index(l) - (j - 1) * t_i_length;
      urbanz0(n, z1_uv(i, j), z1_tq(i, j), L.urban_hgt_gb(l), L.urban_hwr_gb(l), L.urban_disp_gb(l), z0m_mat,
              L.z0m_surft(l, n), L.z0h_surft(l, n));
      urbanz0(nr, z1_uv(i, j), z1_tq(i, j), L.urban_hgt_gb(l), L.urban_hwr_gb(l), L.urban_disp_gb(l), z0m_mat,
              L.z0m_surft(l, nr), L.z0h_surft(l, nr));
    }
  }

  // formdrag /= effective_z0
  A2<double> wind_profile_factor(1, land_pts, 1, nsurft), z0m_eff_surft(1, land_pts, 1, nsurft);
  for (int n = 1; n <= nsurft; ++n)
    for (int l = 1; l <= land_pts; ++l) {
      wind_profile_factor(l, n) = 1.0;
      z0m_eff_surft(l, n) = L.z0m_surft(l, n);
    }

  A2<double> chn(1, land_pts, 1, nsurft), dq(1, land_pts, 1, nsurft), epdt(1, land_pts, 1, 1);
  A2<double> cd_surft(1, land_pts, 1, nsurft), ch_surft(1, land_pts, 1, nsurft), cd_std(1, land_pts, 1, nsurft),
      v_s_surft(1, land_pts, 1, nsurft), v_s_std(1, land_pts, 1, nsurft), recip_l_mo_surft(1, land_pts, 1, nsurft),
      u_s_iter_surft(1, land_pts, 1, nsurft), rhokm_1_surft(1, land_pts, 1, nsurft);
  A1<double> empty_v(1, 1);
  const V1<double> no_v{nullptr, 1};
  for (int n = 1; n <= nsurft; ++n) {
    for (int k = 1; k <= L.surft_pts(n); ++k) {
      const int l = L.surft_index(k, n);
      const int j = (L.land_index(l) - 1) / t_i_length + 1;
      const int i = L.land_index(l) - (j - 1) * t_i_length;
      const double zetam = std::log((z1_uv(i, j) + L.z0m_surft(l, n)) / L.z0m_surft(l, n));
      const double zetah = std::log((z1_tq(i, j) + L.z0m_surft(l, n)) / L.z0h_surft(l, n));
      chn(l, n) = (vkman / zetah) * (vkman / zetam) * wind_profile_factor(l, n);
      dq(l, n) = qw_1(i, j) - qstar_surft(l, n);
      epdt(l, 1) = 0.0;
    }
    sf_resist(land_pts, L.surft_pts(n), L.land_index, icol(L.surft_index, n),
              n <= int(jules_snow_mod::cansnowtile.size()) && jules_snow_mod::cansnowtile[n - 1], icol(L.canopy_surft, n),
              icol(L.catch_surft, n), icol(chn, n), icol(dq, n), icol(epdt, 1), icol(L.flake, n), icol(L.gc_surft, n),
              icol(gcan_snow, n), icol(gc_stom_surft, n), no_v, no_v, icol(snowdep_surft, n), icol(L.snow_surft, n),
              vshr_land, icol(L.tstar_surft, n), icol(L.fracaero_t, n), icol(L.fracaero_s, n), icol(L.resfs, n),
              icol(L.resft, n), no_v, false, false);
  }
  for (int n = 1; n <= nsurft; ++n)
    sf_rib(land_pts, L.surft_pts(n), L.land_index, icol(L.surft_index, n), bq_1, bt_1, icol(qstar_surft, n),
           icol(q_elev, n), icol(L.resft, n), icol(t_elev, n), icol(L.tstar_surft, n), vshr_land, icol(L.z0h_surft, n),
           icol(L.z0m_surft, n), icol(zdt_surft, n), z1_tq, z1_uv, false, icol(rib_surft, n), icol(db_surft, n));

  for (int n = 1; n <= nsurft; ++n) {
    fcdch(jules_surface_mod::cor_mo_iter, land_pts, L.surft_pts(n), icol(L.surft_index, n), L.land_index,
          icol(db_surft, n), vshr_land, icol(z0m_eff_surft, n), icol(L.z0h_surft, n), zh, z1_uv, z1_uv_top, z1_tq,
          z1_tq_top, icol(wind_profile_factor, n), ddmfx, jules_sea_seaice_mod::ip_ss_solid,
          jules_sea_seaice_mod::charnock, charnock_w, false, jules_surface_mod::l_mo_buoyancy_calc, icol(cd_surft, n),
          icol(ch_surft, n), icol(cd_std, n), icol(v_s_surft, n), icol(v_s_std, n), icol(recip_l_mo_surft, n),
          icol(u_s_iter_surft, n),
          n <= int(jules_snow_mod::cansnowtile.size()) && jules_snow_mod::cansnowtile[n - 1], icol(L.canopy_surft, n),
          icol(L.catch_surft, n), icol(L.flake, n), icol(L.gc_surft, n), icol(gcan_snow, n), no_v, no_v,
          icol(snowdep_surft, n), icol(L.snow_surft, n), icol(canhc_surf, n), icol(dzsurf, n), icol(qstar_surft, n),
          icol(q_elev, n), icol(radnet_surft, n), icol(L.snowdepth_surft, n), timestep, icol(t_elev, n),
          icol(tsurf, n), icol(L.tstar_surft, n), icol(L.vfrac_surft, n), icol(L.emis_surft, n), L.emis_soil,
          icol(L.anthrop_heat_surft, n), icol(L.alpha1, n), icol(hcons_surf, n), icol(ashtf_surft, n), rhostar, bq_1,
          bt_1);
  }
  // cor_mo_iter >= use_correct_ustar (Improve_Initial_Guess)
  for (int n = 1; n <= nsurft; ++n)
    for (int k = 1; k <= L.surft_pts(n); ++k) {
      const int l = L.surft_index(k, n);
      u_s_std_surft(l, n) = v_s_std(l, n);
    }

  for (int n = 1; n <= nsurft; ++n)
    for (int k = 1; k <= L.surft_pts(n); ++k) {
      const int l = L.surft_index(k, n);
      const int j = (L.land_index(l) - 1) / t_i_length + 1;
      const int i = L.land_index(l) - (j - 1) * t_i_length;
      cd_land(i, j) = cd_land(i, j) + tile_frac(l, n) * cd_surft(l, n);
      ch_land(i, j) = ch_land(i, j) + tile_frac(l, n) * ch_surft(l, n);
      rhokm_1_surft(l, n) = rhostar_mom(i, j) * cd_surft(l, n) * vshr_land(i, j);
      rhokm_land(i, j) = rhokm_land(i, j) + tile_frac(l, n) * rhokm_1_surft(l, n);
      L.rhokh_surft(l, n) = rhostar_mom(i, j) * ch_surft(l, n) * vshr_land(i, j);
    }
  if (jules_vegetation_mod::can_model == 4) {
    for (int n = 1; n <= npft; ++n)
      if (n <= int(jules_snow_mod::cansnowtile.size()) && jules_snow_mod::cansnowtile[n - 1])
        for (int k = 1; k <= L.surft_pts(n); ++k) {
          const int l = L.surft_index(k, n);
          const int j = (L.land_index(l) - 1) / t_i_length + 1;
          const int i = L.land_index(l) - (j - 1) * t_i_length;
          rhokh_can(l, n) = rhostar(i, j) * cp / (43.0 / (std::sqrt(cd_surft(l, n)) * vshr_land(i, j)));
        }
  }

  const double lh0 = lc;
  const double sea_point = 0.0;
  for (int n = 1; n <= nsurft; ++n) {
    for (int k = 1; k <= L.surft_pts(n); ++k) {
      const int l = L.surft_index(k, n);
      const int j = (L.land_index(l) - 1) / t_i_length + 1;
      const int i = L.land_index(l) - (j - 1) * t_i_length;
      dq(l, n) = qw_1(i, j) - qstar_surft(l, n);
      epdt(l, 1) = -rhostar(i, j) * ch_surft(l, n) * vshr_land(i, j) * dq(l, n) * timestep;
    }
    sf_resist(land_pts, L.surft_pts(n), L.land_index, icol(L.surft_index, n),
              n <= int(jules_snow_mod::cansnowtile.size()) && jules_snow_mod::cansnowtile[n - 1], icol(L.canopy_surft, n),
              icol(L.catch_surft, n), icol(ch_surft, n), icol(dq, n), icol(epdt, 1), icol(L.flake, n), icol(L.gc_surft, n),
              icol(gcan_snow, n), icol(gc_stom_surft, n), no_v, no_v, icol(snowdep_surft, n), icol(L.snow_surft, n),
              vshr_land, icol(L.tstar_surft, n), icol(L.fracaero_t, n), icol(L.fracaero_s, n), icol(L.resfs, n),
              icol(L.resft, n), no_v, false, false);
    sf_flux(land_pts, L.surft_pts(n), L.land_index, icol(L.surft_index, n), icol(canhc_surf, n), icol(dzsurf, n),
            icol(hcons_surf, n), icol(ashtf_surft, n), icol(qstar_surft, n), icol(q_elev, n), icol(radnet_surft, n),
            icol(L.resft, n), icol(L.rhokh_surft, n), icol(L.snowdepth_surft, n), timestep, icol(t_elev, n),
            icol(tsurf, n), icol(L.tstar_surft, n), icol(L.vfrac_surft, n), icol(rhokh_can, n), icol(L.z0h_surft, n),
            icol(z0m_eff_surft, n), z1_tq, lh0, icol(L.emis_surft, n), L.emis_soil, 1.0,
            icol(L.anthrop_heat_surft, n), false, icol(L.alpha1, n), icol(L.ashtf_prime_surft, n),
            icol(L.fqw_surft, n), icol(L.epot_surft, n), icol(L.ftl_surft, n), icol(L.dtstar_surft, n), sea_point,
            icol(L.fracaero_s, n));
    for (int k = 1; k <= L.surft_pts(n); ++k) {
      const int l = L.surft_index(k, n);
      const int j = (L.land_index(l) - 1) / t_i_length + 1;
      const int i = L.land_index(l) - (j - 1) * t_i_length;
      ftl_1(i, j) = ftl_1(i, j) + flandg(i, j) * tile_frac(l, n) * L.ftl_surft(l, n);
      fqw_1(i, j) = fqw_1(i, j) + flandg(i, j) * tile_frac(l, n) * L.fqw_surft(l, n);
    }
  }
  for (int n = 1; n <= nsurft; ++n)
    stdev1(land_pts, L.surft_pts(n), L.land_index, icol(L.surft_index, n), flandg, bq_1, bt_1, icol(L.fqw_surft, n),
           icol(L.ftl_surft, n), icol(rhokm_1_surft, n), rhostar, vshr_land, icol(L.z0m_surft, n), z1_tq,
           icol(tile_frac, n), q1_sd, t1_sd);

  bool l_cdr10m_snow = false;
  if (jules_science_fixes_mod::l_fix_wind_snow) {
    for (int n = 1; n <= nsurft; ++n)
      if (n <= int(jules_snow_mod::cansnowtile.size()) && jules_snow_mod::cansnowtile[n - 1] &&
          n <= int(jules_snow_mod::unload_rate_u.size()) && jules_snow_mod::unload_rate_u[n - 1] != 0.0)
        l_cdr10m_snow = true;
  }
  if (sf_diag.suv10m_n) {
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i) {
        sf_diag.cdr10m_n(i, j) = 0.0;
        sf_diag.cd10m_n(i, j) = 0.0;
      }
  }
  // su10 / sv10 / sq1p5 / st1p5 off, suv10m_n on
  for (int n = 1; n <= nsurft; ++n)
    sfl_int(land_pts, L.surft_pts(n), l_cdr10m_snow, icol(L.surft_index, n), L.land_index, flandg, vshr_land,
            icol(cd_std, n), icol(cd_surft, n), icol(ch_surft, n), icol(tile_frac, n), icol(z0m_eff_surft, n),
            icol(L.z0m_surft, n), icol(L.z0h_surft, n), icol(recip_l_mo_surft, n), icol(v_s_surft, n),
            icol(v_s_std, n), z1_uv, z1_tq, icol(db_surft, n), sf_diag, cdr10m, sf_diag.cdr10m_n, sf_diag.cd10m_n,
            icol(L.chr1p5m, n), no_v);
  L.rib_surft = rib_surft;
  return l_cdr10m_snow;
}

}  // namespace lfric::physics
