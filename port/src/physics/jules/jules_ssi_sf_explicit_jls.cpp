// jules_ssi_sf_explicit (JULES jules/science/surface/jules_ssi_sf_explicit_jls.f90).
#include "physics/jules/jules_ssi_sf_explicit_jls.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/jules/calc_air_dens_jls_mod.hpp"
#include "physics/jules/fcdch.hpp"
#include "physics/jules/ice_formdrag_lupkes_mod.hpp"
#include "physics/jules/modules/c_kappai_mod.hpp"
#include "physics/jules/modules/csigma_mod.hpp"
#include "physics/jules/modules/jules_science_fixes_mod.hpp"
#include "physics/jules/modules/jules_sea_seaice_mod.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/theta_field_sizes_mod.hpp"
#include "physics/jules/sf_flux_mod.hpp"
#include "physics/jules/sf_rib.hpp"
#include "physics/jules/sfl_int_mod.hpp"
#include "physics/jules/stdev1.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/um/modules/timestep_mod.hpp"
#include "physics/um/modules/water_constants_mod.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics {

namespace {
// The (i,j) and (points) views of level k of an (i,j,k) array.
V2<double> lev2(V3<double> a, int k) { return {a.p + std::size_t(k - a.lo3) * a.n1 * a.n2, a.lo1, a.n1, a.lo2}; }
V1<double> lev1(V3<double> a, int k) { return {a.p + std::size_t(k - a.lo3) * a.n1 * a.n2, 1}; }
V1<double> as1(V2<double> a) { return {a.p, 1}; }
V1<double> as1(A2<double>& a) { return {a.v.data(), 1}; }
// Column n of an (i,n) array, as a (points) array.
V1<int> col(V2<int> a, int n) { return {a.p + std::size_t(n - a.lo2) * a.n1, 1}; }
V1<double> col(V2<double> a, int n) { return {a.p + std::size_t(n - a.lo2) * a.n1, 1}; }
}  // namespace

void jules_ssi_sf_explicit(int nice, int nice_use, V2<double> bq_1, V2<double> bt_1, V2<double> z1_uv,
                           V2<double> z1_uv_top, V2<double> z1_tq, V2<double> z1_tq_top, V2<double> qw_1,
                           V2<double> tl_1, V2<double> flandg, V3<double> ice_fract_cat, V3<double> k_sice,
                           V2<double> charnock_w, V2<double> pstar, V2<double> lw_down, V2<double> zh,
                           V2<double> ddmfx, bool l_mr_physics, V3<double> ti, V3<double> ti_cat, V2<double> tstar_sea,
                           V3<double> tstar_sice_cat, V2<double> z_land, bool l_spec_z0, V2<double> z0m_scm,
                           V2<double> z0h_scm, bool l_cdr10m_snow,
                           strnewsfdiag& sf_diag, V2<double> z0msea, V2<double> rhostar, V2<double> fqw_1,
                           V2<double> ftl_1, V2<double> t1_sd, V2<double> q1_sd, V2<double> cdr10m,
                           V2<double> recip_l_mo_sea, V3<double> radnet_sice, V2<double> rhokm_ssi,
                           V2<double> alpha1_sea, V3<double> alpha1_sice, V3<double> ashtf_prime,
                           V2<double> ashtf_prime_sea, V3<double> fqw_ice, V3<double> ftl_ice,
                           V3<double> rhokh_1_sice_ncats, V2<double> rhokh_sea, V2<double> dtstar_sea,
                           V3<double> dtstar_sice, V2<double> chr1p5m_ssi_mean, V2<double> vshr_ssi,
                           V2<double> cd_ssi, V2<double> ch_ssi, V2<double> rhokh_1_sice, V2<double> rib_sea,
                           V2<double> z0h_sea, V3<double> rib_ice, V3<double> z0m_ice, V3<double> z0h_ice,
                           V2<double> ice_fract, V1<int> ssi_index, V1<int> sea_index, V2<double> fssi_ij,
                           V1<double> sea_frac, V2<int> sice_index_ncat, V2<double> sice_frac_ncat,
                           V1<int> sice_pts_ncat, int ssi_pts, int sea_pts, V2<double> sw_sicat,
                           V1<double> sw_sea) {
  using namespace jules_sea_seaice_mod;
  using csigma::sbcon;
  using planet_constants_mod::c_virtual;
  using planet_constants_mod::g;
  using planet_constants_mod::r;
  using planet_constants_mod::vkman;
  using planet_constants_mod::ls;
  using water_constants_mod::lc;
  using water_constants_mod::tm;
  const int t_i_length = theta_field_sizes::t_i_length;
  const int t_j_length = theta_field_sizes::t_j_length;
  const int npts = t_i_length * t_j_length;
  const double epsil = planet_constants_mod::repsilon;
  const double timestep = timestep_mod::timestep;
  (void)nice;
  (void)ti_cat;
  (void)ssi_pts;
  (void)ddmfx;
  (void)charnock_w;
  (void)zh;
  (void)alpha1_sice;

  // Options this port does not cover (none of them is used by the BOMEX case).
  if (l_icerough_prognostic) throw std::runtime_error("jules_ssi_sf_explicit: l_icerough_prognostic not ported");
  if (!l_iceformdrag_lupkes) throw std::runtime_error("jules_ssi_sf_explicit: .not. l_iceformdrag_lupkes not ported");
  if (iseasurfalg != ip_ss_coare_mq && iseasurfalg != ip_ss_fixed)
    throw std::runtime_error("jules_ssi_sf_explicit: iseasurfalg other than coare and fixed not ported");
  if (sf_diag.l_tau_1 || sf_diag.l_tau_surft || sf_diag.l_cd_ssi || sf_diag.l_ch_ssi || sf_diag.l_radnet_sea ||
      sf_diag.sfme || sf_diag.l_t10m || sf_diag.l_q10m)
    throw std::runtime_error("jules_ssi_sf_explicit: optional sea/sea-ice diagnostics not ported");
  if (jules_surface_mod::i_modiscopt != jules_surface_mod::on)
    throw std::runtime_error("jules_ssi_sf_explicit: i_modiscopt off not ported");
  // Local arrays
  A1<double> array_zero(1, npts), array_one(1, npts), array_emis(1, npts), zdt_dummy(1, npts), dzssi(1, npts),
      hcons_sea(1, npts), canhc_sea(1, npts), dzdummy(1, npts), epot_sea(1, npts), epot_ice(1, npts);
  A2<double> radnet_sea(1, t_i_length, 1, t_j_length), db_sea(1, t_i_length, 1, t_j_length),
      rhokm_ssi_nohalo(1, t_i_length, 1, t_j_length), cd_sea(1, t_i_length, 1, t_j_length),
      ch_sea(1, t_i_length, 1, t_j_length), cd_std_sea(1, t_i_length, 1, t_j_length),
      v_s_sea(1, t_i_length, 1, t_j_length), v_s_std_sea(1, t_i_length, 1, t_j_length),
      u_s_std_sea(1, t_i_length, 1, t_j_length), qs1(1, t_i_length, 1, t_j_length),
      qstar_sea(1, t_i_length, 1, t_j_length), qstar_ice(1, t_i_length, 1, t_j_length),
      rhostar_sea(1, t_i_length, 1, t_j_length), rhostarmom_sea(1, t_i_length, 1, t_j_length),
      rhostar_ice(1, t_i_length, 1, t_j_length), rhostarmom_ice(1, t_i_length, 1, t_j_length),
      qv_star(1, t_i_length, 1, t_j_length), z0m_miz(1, t_i_length, 1, t_j_length),
      z0h_miz(1, t_i_length, 1, t_j_length), cd_miz(1, t_i_length, 1, t_j_length),
      cd_ice_mean(1, t_i_length, 1, t_j_length), ch_ice_mean(1, t_i_length, 1, t_j_length),
      tstar_sice(1, t_i_length, 1, t_j_length), z1_tq_sea(1, t_i_length, 1, t_j_length),
      z1_tq_ctile(1, t_i_length, 1, t_j_length), z1_tq_top_sea(1, t_i_length, 1, t_j_length),
      z1_tq_top_ctile(1, t_i_length, 1, t_j_length), e_sea(1, t_i_length, 1, t_j_length),
      h_sea(1, t_i_length, 1, t_j_length), chr1p5m_sea(1, t_i_length, 1, t_j_length),
      chr10m_sea(1, 1, 1, 1);
  A3<double> cd_ice(1, t_i_length, 1, t_j_length, 1, nice_use), ch_ice(1, t_i_length, 1, t_j_length, 1, nice_use),
      db_ice(1, t_i_length, 1, t_j_length, 1, nice_use), v_s_ice(1, t_i_length, 1, t_j_length, 1, nice_use),
      recip_l_mo_ice(1, t_i_length, 1, t_j_length, 1, nice_use),
      qstar_ice_cat(1, t_i_length, 1, t_j_length, 1, nice_use), ashtf(1, t_i_length, 1, t_j_length, 1, nice_use),
      chr1p5m_sice(1, t_i_length, 1, t_j_length, 1, nice_use);
  A2<double> ashtf_sea(1, t_i_length, 1, t_j_length);
  A2<double> cd_std_ice(1, npts, 1, nice_use), v_s_std_ice(1, npts, 1, nice_use), u_s_std_ice(1, npts, 1, nice_use);
  A2<double> db_ice_mean(1, t_i_length, 1, t_j_length);

  for (int i = 1; i <= npts; ++i) {
    array_zero(i) = 0.0;
    array_one(i) = 1.0;
    zdt_dummy(i) = 0.0;
  }
  for (int j = 1; j <= nice_use; ++j)
    for (int i = 1; i <= npts; ++i) {
      cd_std_ice(i, j) = 0.0;
      v_s_std_ice(i, j) = 0.0;
      u_s_std_ice(i, j) = 0.0;
    }
  for (int j = 1; j <= t_j_length; ++j)
    for (int i = 1; i <= t_i_length; ++i) {
      radnet_sea(i, j) = 0.0;
      z0h_sea(i, j) = z0hsea;
      z0m_miz(i, j) = z0miz;
      z0h_miz(i, j) = z0h_z0m_miz * z0m_miz(i, j);
      rib_sea(i, j) = 0.0;
      db_sea(i, j) = 0.0;
      rhokm_ssi(i, j) = 0.0;
      rhokm_ssi_nohalo(i, j) = 0.0;
      cd_ssi(i, j) = 0.0;
      ch_ssi(i, j) = 0.0;
      h_sea(i, j) = 0.0;
      e_sea(i, j) = 0.0;
    }
  for (int k = 1; k <= nice_use; ++k)
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i) {
        radnet_sice(i, j, k) = 0.0;
        rib_ice(i, j, k) = 0.0;
        db_ice(i, j, k) = 0.0;
        ftl_ice(i, j, k) = 0.0;
        fqw_ice(i, j, k) = 0.0;
        cd_ice(i, j, k) = 0.0;
        ch_ice(i, j, k) = 0.0;
        v_s_ice(i, j, k) = 0.0;
        recip_l_mo_ice(i, j, k) = 0.0;
        // l_icerough_prognostic is .false.
        z0m_ice(i, j, k) = z0sice;
        z0h_ice(i, j, k) = z0h_z0m_sice * z0m_ice(i, j, k);
      }

  // net radiation over the sea and each sea-ice category
  for (int k = 1; k <= sea_pts; ++k) {
    const int l = sea_index(k);
    const int j = (ssi_index(l) - 1) / t_i_length + 1;
    const int i = ssi_index(l) - (j - 1) * t_i_length;
    radnet_sea(i, j) = sw_sea(l) + emis_sea * (lw_down(i, j) - sbcon * fipow(tstar_sea(i, j), 4));
  }
  for (int n = 1; n <= nice_use; ++n)
    for (int k = 1; k <= sice_pts_ncat(n); ++k) {
      const int l = sice_index_ncat(k, n);
      const int j = (ssi_index(l) - 1) / t_i_length + 1;
      const int i = ssi_index(l) - (j - 1) * t_i_length;
      radnet_sice(i, j, n) = sw_sicat(l, n) + emis_sice * (lw_down(i, j) - sbcon * fipow(tstar_sice_cat(i, j, n), 4));
    }

  // heights of the lowest levels relative to the sea (ctile_orog_fix == correct_sea_only: the coastal-tile heights
  // z1_tq_ctile keep no land-height correction)
  for (int j = 1; j <= t_j_length; ++j)
    for (int i = 1; i <= t_i_length; ++i) {
      z1_tq_sea(i, j) = z1_tq(i, j);
      z1_tq_ctile(i, j) = z1_tq(i, j);
    }
  if (jules_sea_seaice_mod::l_ctile)
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i)
        if ((flandg(i, j) > 0.0) && (flandg(i, j) < 1.0)) z1_tq_sea(i, j) = z1_tq(i, j) + z_land(i, j);
  // i_modiscopt == on
  for (int j = 1; j <= t_j_length; ++j)
    for (int i = 1; i <= t_i_length; ++i) {
      z1_tq_top_sea(i, j) = z1_tq_top(i, j);
      z1_tq_top_ctile(i, j) = z1_tq_top(i, j);
    }
  if (jules_sea_seaice_mod::l_ctile)
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i)
        if ((flandg(i, j) > 0.0) && (flandg(i, j) < 1.0)) z1_tq_top_sea(i, j) = z1_tq_top(i, j) + z_land(i, j);

  int sice_pts_use = 0;
  A1<int> sice_index_use(1, ssi_pts);
  A1<double> sice_frac_use(1, ssi_pts);
  if (nice_use > 1) {
    // the ice fraction and area-weighted surface temperature over the categories
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i) {
        ice_fract(i, j) = 0.0;
        tstar_sice(i, j) = 0.0;
        for (int n = 1; n <= nice_use; ++n)
          if (ice_fract_cat(i, j, n) > 0.0) {
            ice_fract(i, j) = ice_fract(i, j) + ice_fract_cat(i, j, n);
            tstar_sice(i, j) = tstar_sice(i, j) + tstar_sice_cat(i, j, n) * ice_fract_cat(i, j, n);
          }
        if (ice_fract(i, j) > 0.0) tstar_sice(i, j) = tstar_sice(i, j) / ice_fract(i, j);
      }
    for (int i = 1; i <= ssi_pts; ++i) {
      sice_index_use(i) = 0;
      sice_frac_use(i) = 0.0;
    }
    for (int l = 1; l <= ssi_pts; ++l) {
      int first_counter = 0;
      for (int n = 1; n <= nice_use; ++n)
        if (sice_frac_ncat(l, n) > 0.0) {
          if (first_counter == 0) {
            sice_pts_use = sice_pts_use + 1;
            sice_index_use(sice_pts_use) = l;
            first_counter = 1;
          }
          sice_frac_use(l) = sice_frac_use(l) + sice_frac_ncat(l, n);
        }
    }
  } else {
    sice_pts_use = sice_pts_ncat(1);
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i) {
        ice_fract(i, j) = ice_fract_cat(i, j, 1);
        tstar_sice(i, j) = tstar_sice_cat(i, j, 1);
      }
    for (int i = 1; i <= ssi_pts; ++i) {
      sice_index_use(i) = sice_index_ncat(i, 1);
      sice_frac_use(i) = sice_frac_ncat(i, 1);
    }
  }

  // saturation humidities
  if (l_mr_physics) {
    qsat_mix(qs1.v.data(), &tl_1(1, 1), &pstar(1, 1), npts);
    qsat_mix(qstar_sea.v.data(), &tstar_sea(1, 1), &pstar(1, 1), npts);
    qsat_mix(qstar_ice.v.data(), tstar_sice.v.data(), &pstar(1, 1), npts);
    for (int n = 1; n <= nice_use; ++n)
      qsat_mix(&qstar_ice_cat(1, 1, n), &tstar_sice_cat(1, 1, n), &pstar(1, 1), npts);
  } else {
    throw std::runtime_error("jules_ssi_sf_explicit: l_mr_physics false not ported");
  }

  for (int j = 1; j <= t_j_length; ++j)
    for (int i = 1; i <= t_i_length; ++i) {
      rhostar_sea(i, j) = rhostar(i, j);
      rhostarmom_sea(i, j) = rhostar(i, j);
      rhostar_ice(i, j) = rhostar(i, j);
      rhostarmom_ice(i, j) = rhostar(i, j);
    }
  if (jules_science_fixes_mod::l_accurate_rho) {
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i) qv_star(i, j) = SeaSalinityFactor * qstar_sea(i, j);
    calc_air_dens(l_mr_physics, qv_star, rhostar_sea, rhostarmom_sea);
    calc_air_dens(l_mr_physics, qw_1, rhostar_ice, rhostarmom_ice);
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i)
        rhostar(i, j) = (1.0 - ice_fract(i, j)) * rhostar_sea(i, j) + ice_fract(i, j) * rhostar_ice(i, j);
  }

  // sea and sea-ice surface properties
  const double kappa_seasurf = c_kappai_mod::kappa_seasurf, dzsea = c_kappai_mod::dzsea;
  for (int i = 1; i <= npts; ++i) {
    dzssi(i) = dzsea;
    hcons_sea(i) = kappa_seasurf;
    canhc_sea(i) = hcap_sea;
    dzdummy(i) = 2.0;
  }
  for (int j = 1; j <= t_j_length; ++j)
    for (int i = 1; i <= t_i_length; ++i) {
      ashtf_sea(i, j) = 2.0 * kappa_seasurf / dzsea;
      alpha1_sea(i, j) = 0.0;
    }
  for (int n = 1; n <= nice_use; ++n)
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i) {
        ashtf(i, j, n) = k_sice(i, j, n);
        alpha1_sice(i, j, n) = 0.0;
      }

  for (int j = 1; j <= t_j_length; ++j)
    for (int i = 1; i <= t_i_length; ++i) {
      const double d_t = tstar_sea(i, j) - tl_1(i, j);
      if (d_t > 0.05 || d_t < -0.05) {
        alpha1_sea(i, j) = (qstar_sea(i, j) - qs1(i, j)) / d_t;
      } else if (tl_1(i, j) > tm) {
        alpha1_sea(i, j) =
            epsil * lc * qs1(i, j) * (1.0 + c_virtual * qs1(i, j)) / (r * tl_1(i, j) * tl_1(i, j));
      } else {
        alpha1_sea(i, j) =
            epsil * ls * qs1(i, j) * (1.0 + c_virtual * qs1(i, j)) / (r * tl_1(i, j) * tl_1(i, j));
      }
    }
  // with several categories each its own saturation humidity, with one the mean
  const int n_alpha = nice_use > 1 ? nice_use : 1;
  for (int n = 1; n <= n_alpha; ++n)
  for (int j = 1; j <= t_j_length; ++j)
    for (int i = 1; i <= t_i_length; ++i) {
      const double d_t = tstar_sice_cat(i, j, n) - tl_1(i, j);
      if (d_t > 0.05 || d_t < -0.05) {
        alpha1_sice(i, j, n) = ((nice_use > 1 ? qstar_ice_cat(i, j, n) : qstar_ice(i, j)) - qs1(i, j)) / d_t;
      } else if (tl_1(i, j) > tm) {
        alpha1_sice(i, j, n) =
            epsil * lc * qs1(i, j) * (1.0 + c_virtual * qs1(i, j)) / (r * tl_1(i, j) * tl_1(i, j));
      } else {
        alpha1_sice(i, j, n) =
            epsil * ls * qs1(i, j) * (1.0 + c_virtual * qs1(i, j)) / (r * tl_1(i, j) * tl_1(i, j));
      }
    }

  // iseasurfalg == coare: z0h_sea keeps its initial value (CASE DEFAULT)
  if (iseasurfalg == ip_ss_fixed) {
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i) z0h_sea(i, j) = z0hsea;
  }
  if (l_spec_z0) {
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i)
        if (z0h_scm(i, j) > 0.0) z0h_sea(i, j) = z0h_scm(i, j);
  }

  // bulk Richardson numbers
  sf_rib(ssi_pts, sea_pts, ssi_index, sea_index, bq_1, bt_1, as1(qstar_sea), as1(qw_1), array_one.view(), as1(tl_1),
         as1(tstar_sea), vshr_ssi, as1(z0h_sea), as1(z0msea), array_zero.view(), z1_tq_sea, z1_uv, false,
         as1(rib_sea), as1(db_sea));
  if (nice_use > 1) {
    for (int n = 1; n <= nice_use; ++n)
      sf_rib(ssi_pts, sice_pts_ncat(n), ssi_index, col(sice_index_ncat, n), bq_1, bt_1, lev1(qstar_ice_cat, n),
             as1(qw_1), array_one.view(), as1(tl_1), lev1(tstar_sice_cat, n), vshr_ssi, lev1(z0h_ice, n),
             lev1(z0m_ice, n), array_zero.view(), z1_tq_sea, z1_uv, false, lev1(rib_ice, n), lev1(db_ice, n));
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i) db_ice_mean(i, j) = 0.0;
    for (int n = 1; n <= nice_use; ++n)
      for (int k = 1; k <= sice_pts_ncat(n); ++k) {
        const int l = sice_index_ncat(k, n);
        const int j = (ssi_index(l) - 1) / t_i_length + 1;
        const int i = ssi_index(l) - (j - 1) * t_i_length;
        if (ice_fract(i, j) > 0.0)
          db_ice_mean(i, j) = db_ice_mean(i, j) + (sice_frac_ncat(l, n) * db_ice(i, j, n) / ice_fract(i, j));
      }
  } else {
    sf_rib(ssi_pts, sice_pts_use, ssi_index, sice_index_use.view(), bq_1, bt_1, lev1(qstar_ice_cat, 1), as1(qw_1),
           array_one.view(), as1(tl_1), lev1(tstar_sice_cat, 1), vshr_ssi, lev1(z0h_ice, 1), lev1(z0m_ice, 1),
           array_zero.view(), z1_tq_sea, z1_uv, false, lev1(rib_ice, 1), lev1(db_ice, 1));
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i) db_ice_mean(i, j) = db_ice(i, j, 1);
  }

  // exchange coefficients
  fcdch(jules_surface_mod::cor_mo_iter, ssi_pts, sea_pts, sea_index, ssi_index, as1(db_sea), vshr_ssi, as1(z0msea),
        as1(z0h_sea), zh, z1_uv, z1_uv_top, z1_tq_ctile, z1_tq_top_ctile, array_one.view(), ddmfx, iseasurfalg,
        charnock, charnock_w, false, false, as1(cd_sea), as1(ch_sea), as1(cd_std_sea), as1(v_s_sea),
        as1(v_s_std_sea), as1(recip_l_mo_sea), as1(u_s_std_sea));
  if (nice_use > 1) {
    for (int n = 1; n <= nice_use; ++n)
      fcdch(jules_surface_mod::cor_mo_iter, ssi_pts, sice_pts_ncat(n), col(sice_index_ncat, n), ssi_index,
            lev1(db_ice, n), vshr_ssi, lev1(z0m_ice, n), lev1(z0h_ice, n), zh, z1_uv, z1_uv_top, z1_tq_ctile,
            z1_tq_top_ctile, array_one.view(), ddmfx, ip_ss_solid, charnock, charnock_w, false, false,
            lev1(cd_ice, n), lev1(ch_ice, n), col(cd_std_ice, n), lev1(v_s_ice, n), col(v_s_std_ice, n),
            lev1(recip_l_mo_ice, n), col(u_s_std_ice, n));
  } else {
    fcdch(jules_surface_mod::cor_mo_iter, ssi_pts, sice_pts_use, sice_index_use.view(), ssi_index, lev1(db_ice, 1),
          vshr_ssi, lev1(z0m_ice, 1), lev1(z0h_ice, 1), zh, z1_uv, z1_uv_top, z1_tq_ctile, z1_tq_top_ctile,
          array_one.view(), ddmfx, ip_ss_solid, charnock, charnock_w, false, false, lev1(cd_ice, 1), lev1(ch_ice, 1),
          col(cd_std_ice, 1), lev1(v_s_ice, 1), col(v_s_std_ice, 1), lev1(recip_l_mo_ice, 1), col(u_s_std_ice, 1));
  }
  // !l_icerough_prognostic, l_iceformdrag_lupkes
  ice_formdrag_lupkes(flandg, ice_fract, lev2(z0m_ice, 1), z0msea, lev2(cd_ice, 1), cd_sea, z1_tq_sea, z1_tq_top_sea,
                      cd_miz);

  if (nice_use > 1) {
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i) {
        cd_ice_mean(i, j) = 0.0;
        ch_ice_mean(i, j) = 0.0;
      }
    for (int n = 1; n <= nice_use; ++n)
      for (int k = 1; k <= sice_pts_ncat(n); ++k) {
        const int l = sice_index_ncat(k, n);
        const int j = (ssi_index(l) - 1) / t_i_length + 1;
        const int i = ssi_index(l) - (j - 1) * t_i_length;
        if (ice_fract(i, j) > 0.0) {
          cd_ice_mean(i, j) = cd_ice_mean(i, j) + (sice_frac_ncat(l, n) * cd_ice(i, j, n) / ice_fract(i, j));
          ch_ice_mean(i, j) = ch_ice_mean(i, j) + (sice_frac_ncat(l, n) * ch_ice(i, j, n) / ice_fract(i, j));
        }
      }
  } else {
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i) {
        cd_ice_mean(i, j) = cd_ice(i, j, 1);
        ch_ice_mean(i, j) = ch_ice(i, j, 1);
      }
  }
  for (int j = 1; j <= t_j_length; ++j)
    for (int i = 1; i <= t_i_length; ++i) rhokh_1_sice(i, j) = 0.0;
  for (int n = 1; n <= nice_use; ++n)
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i) rhokh_1_sice_ncats(i, j, n) = 0.0;

  // l_iceformdrag_lupkes
  for (int j = 1; j <= t_j_length; ++j)
    for (int i = 1; i <= t_i_length; ++i) {
      if (flandg(i, j) < 1.0) {
        cd_ssi(i, j) = (1.0 - ice_fract(i, j)) * cd_sea(i, j) + ice_fract(i, j) * (cd_ice_mean(i, j) + cd_miz(i, j));
        ch_ssi(i, j) = (1.0 - ice_fract(i, j)) * ch_sea(i, j) + ice_fract(i, j) * ch_ice_mean(i, j);
      }
    }

  for (int j = 1; j <= t_j_length; ++j)
    for (int i = 1; i <= t_i_length; ++i) {
      if (flandg(i, j) < 1.0) {
        if (nice_use > 1) {
          rhokh_sea(i, j) = rhostar_sea(i, j) * ch_ssi(i, j) * vshr_ssi(i, j);
          for (int n = 1; n <= nice_use; ++n) {
            rhokh_1_sice_ncats(i, j, n) = rhostar_ice(i, j) * ch_ice(i, j, n) * vshr_ssi(i, j);
            if (ice_fract(i, j) != 0.0)
              rhokh_1_sice(i, j) =
                  rhokh_1_sice(i, j) + (rhokh_1_sice_ncats(i, j, n) * ice_fract_cat(i, j, n) / ice_fract(i, j));
          }
          rhokm_ssi(i, j) = ((1.0 - ice_fract(i, j)) * rhostarmom_sea(i, j) * cd_ssi(i, j) * vshr_ssi(i, j)) +
                            (ice_fract(i, j) * rhostarmom_ice(i, j) * cd_ice_mean(i, j) * vshr_ssi(i, j));
        } else {
          rhokh_1_sice_ncats(i, j, 1) = rhostar_ice(i, j) * ch_ssi(i, j) * vshr_ssi(i, j);
          rhokh_1_sice(i, j) = rhokh_1_sice_ncats(i, j, 1);
          rhokm_ssi(i, j) = rhostarmom_ice(i, j) * cd_ssi(i, j) * vshr_ssi(i, j);
        }
        rhokm_ssi_nohalo(i, j) = rhokm_ssi(i, j);
      } else {
        rhokm_ssi(i, j) = 0.0;
        rhokm_ssi_nohalo(i, j) = 0.0;
        rhokh_sea(i, j) = 0.0;
        for (int n = 1; n <= nice_use; ++n) rhokh_1_sice_ncats(i, j, n) = 0.0;
        rhokh_1_sice(i, j) = 0.0;
      }
    }

  // surface fluxes and temperature change over the sea
  for (int i = 1; i <= npts; ++i) array_emis(i) = emis_sea;
  double lh0 = lc;
  double sea_point;
  if (l_use_dtstar_sea) {
    sea_point = 0.0;
  } else {
    sea_point = 1.0;
  }
  // the sea uses rhokh_sea with several categories, rhokh_1_sice with one
  A1<double> resft_sea(1, npts);
  for (int i = 1; i <= npts; ++i) resft_sea(i) = array_one(i) * beta_evap;
  sf_flux(ssi_pts, sea_pts, ssi_index, sea_index, canhc_sea.view(), dzssi.view(), hcons_sea.view(),
          as1(ashtf_sea), as1(qstar_sea), as1(qw_1), as1(radnet_sea), resft_sea.view(),
          nice_use > 1 ? as1(rhokh_sea) : as1(rhokh_1_sice),
          array_zero.view(), timestep, as1(tl_1), as1(tstar_sea), as1(tstar_sea), array_zero.view(),
          array_zero.view(), as1(z0h_sea), as1(z0msea), z1_tq_sea, lh0, array_emis.view(), array_one.view(),
          SeaSalinityFactor, array_zero.view(), false, as1(alpha1_sea), as1(ashtf_prime_sea), as1(e_sea),
          epot_sea.view(), as1(h_sea), as1(dtstar_sea), sea_point);
  for (int k = 1; k <= sea_pts; ++k) {
    const int l = sea_index(k);
    const int j = (ssi_index(l) - 1) / t_i_length + 1;
    const int i = ssi_index(l) - (j - 1) * t_i_length;
    ftl_1(i, j) = ftl_1(i, j) + fssi_ij(i, j) * sea_frac(l) * h_sea(i, j);
    fqw_1(i, j) = fqw_1(i, j) + fssi_ij(i, j) * sea_frac(l) * e_sea(i, j);
  }

  // sea ice
  lh0 = ls;
  for (int i = 1; i <= npts; ++i) array_emis(i) = emis_sice;
  sea_point = 0.0;
  // each category with its own humidity and temperature; one category with the mean humidity and ti
  for (int n = 1; n <= nice_use; ++n)
    sf_flux(ssi_pts, sice_pts_ncat(n), ssi_index, col(sice_index_ncat, n), array_zero.view(), dzdummy.view(),
            lev1(k_sice, n), lev1(ashtf, n), nice_use > 1 ? lev1(qstar_ice_cat, n) : as1(qstar_ice), as1(qw_1),
            lev1(radnet_sice, n), array_one.view(), lev1(rhokh_1_sice_ncats, n), array_zero.view(), timestep,
            as1(tl_1), nice_use > 1 ? lev1(ti_cat, n) : lev1(ti, 1), lev1(tstar_sice_cat, n), array_zero.view(),
            array_zero.view(), lev1(z0h_ice, n), lev1(z0m_ice, n), z1_tq_sea, lh0, array_emis.view(),
            array_one.view(), 1.0, array_zero.view(), false, lev1(alpha1_sice, n), lev1(ashtf_prime, n),
            lev1(fqw_ice, n), epot_ice.view(), lev1(ftl_ice, n), lev1(dtstar_sice, n), sea_point);

  for (int n = 1; n <= nice_use; ++n)
    for (int k = 1; k <= sice_pts_ncat(n); ++k) {
      const int l = sice_index_ncat(k, n);
      const int j = (ssi_index(l) - 1) / t_i_length + 1;
      const int i = ssi_index(l) - (j - 1) * t_i_length;
      ftl_1(i, j) = ftl_1(i, j) + fssi_ij(i, j) * sice_frac_ncat(l, n) * ftl_ice(i, j, n);
      fqw_1(i, j) = fqw_1(i, j) + fssi_ij(i, j) * sice_frac_ncat(l, n) * fqw_ice(i, j, n);
    }

  // standard deviations of level-1 temperature and humidity
  stdev1(ssi_pts, sea_pts, ssi_index, sea_index, fssi_ij, bq_1, bt_1, as1(e_sea), as1(h_sea), as1(rhokm_ssi_nohalo),
         rhostar_sea, vshr_ssi, as1(z0msea), z1_tq_ctile, sea_frac, q1_sd, t1_sd);
  if (nice_use > 1) {
    for (int n = 1; n <= nice_use; ++n)
      stdev1(ssi_pts, sice_pts_ncat(n), ssi_index, col(sice_index_ncat, n), fssi_ij, bq_1, bt_1, lev1(fqw_ice, n),
             lev1(ftl_ice, n), as1(rhokm_ssi_nohalo), rhostar_ice, vshr_ssi, lev1(z0m_ice, n), z1_tq_ctile,
             col(sice_frac_ncat, n), q1_sd, t1_sd);
  } else {
    stdev1(ssi_pts, sice_pts_use, ssi_index, sice_index_use.view(), fssi_ij, bq_1, bt_1, lev1(fqw_ice, 1),
           lev1(ftl_ice, 1), as1(rhokm_ssi_nohalo), rhostar_ice, vshr_ssi, lev1(z0m_ice, 1), z1_tq_ctile,
           col(sice_frac_ncat, 1), q1_sd, t1_sd);
  }

  // iseasurfalg == coare: z0msea_max is not set here (only used by .not. reduced_v1 limited drag)
  double z0msea_max = uninit_value<double>();
  if (iseasurfalg == ip_ss_fixed || iseasurfalg == ip_ss_surf_div) {
    if (i_high_wind_drag == ip_hwdrag_limited || i_high_wind_drag == ip_hwdrag_reduced_v1)
      z0msea_max = z_10m / (std::exp(vkman / std::sqrt(cdn_max_sea)) - 1.0);
  }

  // sea roughness length from the stress
  for (int j = 1; j <= t_j_length; ++j)
    for (int i = 1; i <= t_i_length; ++i) {
      if (flandg(i, j) < 1.0) {
        double tau = rhokm_ssi(i, j) * vshr_ssi(i, j);
        if (ice_fract(i, j) > 0.0) tau = rhostarmom_sea(i, j) * cd_sea(i, j) * vshr_ssi(i, j) * vshr_ssi(i, j);
        // iseasurfalg == coare: CASE DEFAULT, z0msea is left as it is
        if (iseasurfalg == ip_ss_fixed || iseasurfalg == ip_ss_surf_div) {
          // Limit Z0MSEA to 0.154m for TAU very small
          if (rhostarmom_sea(i, j) > std::numeric_limits<double>::epsilon()) {
            z0msea(i, j) = 1.54e-6 / (std::sqrt(tau / rhostarmom_sea(i, j)) + 1.0e-5) +
                           (charnock / g) * (tau / rhostarmom_sea(i, j));
            z0msea(i, j) = fmax2(z0hsea, z0msea(i, j));
          } else {
            z0msea(i, j) = z0hsea;
          }
        }
        switch (i_high_wind_drag) {
          case ip_hwdrag_limited:
            z0msea(i, j) = fmin2(z0msea(i, j), z0msea_max);
            break;
          case ip_hwdrag_reduced_v1: {
            const double u10n = (std::sqrt(tau / rhostarmom_sea(i, j)) / vkman) * std::log(1.0 + z_10m / z0msea(i, j));
            double cdn_lim_loc;
            if (u10n <= u_cdn_max) {
              cdn_lim_loc = cdn_max_sea;
            } else if (u10n > u_cdn_max && u10n < u_cdn_hw) {
              cdn_lim_loc = cdn_max_sea - (cdn_max_sea - cdn_hw_sea) * (u10n - u_cdn_max) / (u_cdn_hw - u_cdn_max);
            } else {
              cdn_lim_loc = cdn_hw_sea;
            }
            if (u10n > 1.0)
              z0msea(i, j) = fmin2(z0msea(i, j), z_10m / (std::exp(vkman / std::sqrt(cdn_lim_loc)) - 1.0));
            break;
          }
          default:
            break;
        }
      }
    }

  if (l_spec_z0) {
    // prescribed surface roughness lengths from the SCM namelist
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i) {
        if (z0m_scm(i, j) > 0.0) z0msea(i, j) = z0m_scm(i, j);
        if (z0h_scm(i, j) > 0.0) z0h_sea(i, j) = z0h_scm(i, j);
      }
  }

  // diagnostics: neutral 10 m winds, 1.5 m exchange (iscrntdiag = decpl2), 10 m exchange for snow
  if (sf_diag.su10 || sf_diag.sv10 || sf_diag.sq1p5 || sf_diag.st1p5 || sf_diag.suv10m_n || sf_diag.l_t10m ||
      sf_diag.l_q10m || l_cdr10m_snow || jules_surface_mod::iscrntdiag == jules_surface_mod::ip_scrndecpl2 ||
      jules_surface_mod::iscrntdiag == jules_surface_mod::ip_scrndecpl3) {
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i) chr1p5m_sea(i, j) = 0.0;
    sfl_int(ssi_pts, sea_pts, l_cdr10m_snow, sea_index, ssi_index, fssi_ij, vshr_ssi, as1(cd_std_sea), as1(cd_sea),
            as1(ch_sea), sea_frac, as1(z0msea), as1(z0msea), as1(z0h_sea), as1(recip_l_mo_sea), as1(v_s_sea),
            as1(v_s_std_sea), z1_uv, z1_tq_ctile, as1(db_sea), sf_diag, cdr10m, sf_diag.cdr10m_n, sf_diag.cd10m_n,
            as1(chr1p5m_sea), V1<double>{nullptr, 1});
    for (int n = 1; n <= nice_use; ++n)
      for (int j = 1; j <= t_j_length; ++j)
        for (int i = 1; i <= t_i_length; ++i) chr1p5m_sice(i, j, n) = 0.0;
    for (int n = 1; n <= nice_use; ++n)
      sfl_int(ssi_pts, sice_pts_ncat(n), l_cdr10m_snow, col(sice_index_ncat, n), ssi_index, fssi_ij, vshr_ssi,
              col(cd_std_ice, n), lev1(cd_ice, n), lev1(ch_ice, n), col(sice_frac_ncat, n), lev1(z0m_ice, n),
              lev1(z0m_ice, n), lev1(z0h_ice, n), lev1(recip_l_mo_ice, n), lev1(v_s_ice, n), col(v_s_std_ice, n),
              z1_uv, z1_tq_ctile, lev1(db_ice, n), sf_diag, cdr10m, sf_diag.cdr10m_n, sf_diag.cd10m_n,
              lev1(chr1p5m_sice, n), V1<double>{nullptr, 1});
    if (nice_use > 1) {
      for (int j = 1; j <= t_j_length; ++j)
        for (int i = 1; i <= t_i_length; ++i) chr1p5m_ssi_mean(i, j) = ((1.0 - ice_fract(i, j)) * chr1p5m_sea(i, j));
      for (int n = 1; n <= nice_use; ++n)
        for (int k = 1; k <= sice_pts_ncat(n); ++k) {
          const int l = sice_index_ncat(k, n);
          const int j = (ssi_index(l) - 1) / t_i_length + 1;
          const int i = ssi_index(l) - (j - 1) * t_i_length;
          chr1p5m_ssi_mean(i, j) = chr1p5m_ssi_mean(i, j) + (sice_frac_ncat(l, n) * chr1p5m_sice(i, j, n));
        }
    } else {
      for (int j = 1; j <= t_j_length; ++j)
        for (int i = 1; i <= t_i_length; ++i) {
          if (ice_fract(i, j) > 0.0) {
            chr1p5m_ssi_mean(i, j) = chr1p5m_sice(i, j, 1);
          } else {
            chr1p5m_ssi_mean(i, j) = chr1p5m_sea(i, j);
          }
        }
    }
  }
}

}  // namespace lfric::physics
