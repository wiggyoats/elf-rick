// excf_nl_9c (UM boundary_layer/excf_nl_9c.f90), ported for the lfric_atm BOMEX configuration:
// flux_grad = Locketal2000, l_use_sml_dsc_fixes = false, l_converge_ga = false, no stochastic physics,
// no water tracers, model_type /= single column. Other options throw.
#include "science/physics_schemes/um/excf_nl_9c.hpp"

#include <cfloat>
#include <cmath>
#include <stdexcept>

#include "support/fortran.hpp"
#include "jules/host/stochastic_physics_run_mod.hpp"
#include "science/physics_schemes/um/excfnl_cci.hpp"
#include "science/physics_schemes/um/excfnl_compin.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/tuning_segments_mod.hpp"

namespace lfric::physics {

void excf_nl_9c(int n, int bl_levels, BLDiag& BL_diag, V2<double> rdz, V2<double> z_uv, V2<double> z_tq,
                V2<double> rho_mix, V2<double> rho_wet_tq, V1<double> rhostar_gb, V1<double> v_s, V1<double> fb_surf,
                V1<double> zhpar, V1<double> zh_prev, V1<double> z_lcl, V2<double> btm, V2<double> bqm,
                V2<double> btm_cld, V2<double> bqm_cld, V1<double> cf_sml, V1<double> cf_dsc,
                V1<double> bflux_surf, V1<double> bflux_surf_sat, V1<double> zeta_s, V1<double> svl_diff_frac,
                V1<double> df_top_over_cp, V1<double> zeta_r, V1<double> bt_top, V1<double> btt_top,
                V1<double> btc_top, V1<double> db_top, V1<double> db_top_cld, V1<double> chi_s_top,
                V1<double> br_fback, V1<double> df_dsct_over_cp, V1<double> zeta_r_dsc, V1<double> bt_dsct,
                V1<double> btt_dsct, V1<double> db_dsct, V1<double> db_dsct_cld, V1<double> chi_s_dsct,
                V1<double> br_fback_dsc, V2<double> db_ga_dry, V2<double> db_noga_dry, V2<double> db_ga_cld,
                V2<double> db_noga_cld, V1<double> dsl_sml, V1<double> dqw_sml, V1<double> dsl_dsc,
                V1<double> dqw_dsc, V2<double> ft_nt, V2<double> fq_nt, V2<double> sl, V2<double> qw,
                V1<int> dsc_removed, V1<int> dsc, V1<int> cumulus, V1<int> coupled, V1<int> ntml, V1<double> zh,
                V1<double> zhsc, V1<double> dscdepth, V1<int> ntdsc, V1<double> zc, V1<double> zc_dsc,
                V1<double> ft_nt_zh, V1<double> ft_nt_zhsc, V1<double> fq_nt_zh, V1<double> fq_nt_zhsc,
                V1<double> dzh, V2<double> rhokm, V2<double> rhokh, V2<double> rhokm_top, V2<double> rhokh_top,
                V1<double> rhokh_top_ent, V1<double> rhokh_dsct_ent, V1<double> rhokh_surf_ent, V2<double> rhof2,
                V2<double> rhofsc, V2<double> f_ngstress, V2<double> tke_nl, V1<double> zdsc_base,
                V1<int> nbdsc) {
  using namespace bl_option_mod;
  using planet_constants_mod::g;
  using planet_constants_mod::vkman;
  (void)zhpar; (void)z_lcl; (void)dzh; (void)ft_nt; (void)fq_nt; (void)fq_nt_zh; (void)fq_nt_zhsc;
  (void)ft_nt_zh; (void)ft_nt_zhsc; (void)dsl_sml; (void)dqw_sml; (void)dsl_dsc; (void)dqw_dsc; (void)rhof2; (void)rhofsc;
  constexpr double c_t = one, dec_thres_clear = one;
  constexpr int n_steps = 3;
  constexpr double s_m = one, a_ngs = 2.7;
  (void)n_steps; (void)s_m; (void)a_ngs; (void)dec_thres_clear;
  if (flux_grad != Locketal2000) throw std::runtime_error("excf_nl_9c: flux_grad option not ported");
  const int bl_seg = tuning_segments_mod::bl_segment_size;
  auto seg_end = [&](int ii) { return (ii + bl_seg - 1) < n ? (ii + bl_seg - 1) : n; };

  // l_rp2 false
  namespace rp = stochastic_physics_run_mod;
  const double a_ent_1 = rp::l_rp2 ? rp::a_ent_1_rp[rp::rp_idx - 1] : 0.23;  // entrainment parameter
  const double g1 = rp::l_rp2 ? rp::g1_rp[rp::rp_idx - 1] : 0.85;            // velocity scale parameter
  (void)g1;
  double a_ent_shr;
  if (rp::l_rp2 && rp::i_rp_scheme == rp::i_rp2b) {
    // (UPSTREAM_ISSUES N19: stph_rp_main_alg sets the whole of a_ent_1_rp to the perturbed value, so the first
    // branch is not taken once the scheme has run)
    const double amin = rp::a_ent_1_rp[rp::rp_min_idx - 1], amax = rp::a_ent_1_rp[rp::rp_max_idx - 1];
    if (amin < 0.23 && amax > 0.23)
      a_ent_shr = ((a_ent_1 - amin) / (amax - 0.23)) *
                  ((rp::a_ent_shr_rp_max * (a_ent_1 - 0.23) / (amax - amin)) -
                   (rp::a_ent_shr_rp * (a_ent_1 - amax) / (0.23 - amin)));
    else
      a_ent_shr = rp::a_ent_shr_rp * a_ent_1 / 0.23;
  } else {
    a_ent_shr = a_ent_shr_nml * a_ent_1 / 0.23;
  }
  (void)a_ent_shr_nml;

  A1<double> rhokm_surf_ent(1, n), rhokm_top_ent(1, n), rhokm_dsct_ent(1, n), rhokm_dsct_top_ent(1, n), v_top(1, n),
      v_sum(1, n), v_top_dsc(1, n), v_sum_dsc(1, n), rho_we(1, n), rho_we_sml(1, n), rho_we_dsc(1, n), v_s_dbl(1, n),
      w_m_top(1, n), prandtl_top(1, n), w_h_top(1, n);
  A2<double> kh_surf(1, n, 1, bl_levels);
  double c_ws = uninit_value<double>();

  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int i = ii; i <= seg_end(ii); ++i) {
      rhokh_surf_ent(i) = zero;
      rhokh_top_ent(i) = zero;
      rhokh_dsct_ent(i) = zero;
      rhokm_surf_ent(i) = zero;
      rhokm_top_ent(i) = zero;
      rhokm_dsct_ent(i) = zero;
      rhokm_dsct_top_ent(i) = zero;
      v_top(i) = zero;
      v_sum(i) = zero;
      v_top_dsc(i) = zero;
      v_sum_dsc(i) = zero;
      rho_we(i) = zero;
      rho_we_sml(i) = zero;
      rho_we_dsc(i) = zero;
      if (fb_surf(i) >= zero) {
        v_s_dbl(i) = v_s(i);
        double wstar3;
        if (coupled(i)) {
          if (entr_smooth_dec == entr_taper_zh) wstar3 = (svl_diff_frac(i) * zhsc(i) + (one - svl_diff_frac(i)) * zh(i)) * fb_surf(i);
          else wstar3 = zhsc(i) * fb_surf(i);
        } else {
          wstar3 = zh(i) * fb_surf(i);
        }
        // flux_grad == Locketal2000
        c_ws = 0.25;
        w_m_top(i) = frpow(v_s(i) * v_s(i) * v_s(i) + c_ws * wstar3, one_third);
        prandtl_top(i) = 0.75 * (v_s_dbl(i) * v_s_dbl(i) * v_s_dbl(i) * v_s_dbl(i) + (one / 25.0) * wstar3 * w_m_top(i)) /
                         (v_s_dbl(i) * v_s_dbl(i) * v_s_dbl(i) * v_s_dbl(i) + (2.0 / 25.0) * wstar3 * w_m_top(i));
        w_h_top(i) = w_m_top(i) / prandtl_top(i);
      } else {
        w_m_top(i) = v_s(i);
        prandtl_top(i) = 0.75;
        w_h_top(i) = w_m_top(i) / prandtl_top(i);
      }
    }

  for (int k = 2; k <= bl_levels; ++k)
    for (int i = 1; i <= n; ++i) {
      rhokh(i, k) = zero;
      rhokm(i, k) = zero;
      rhokh_top(i, k) = zero;
      rhokm_top(i, k) = zero;
      rhof2(i, k) = zero;
      rhofsc(i, k) = zero;
      f_ngstress(i, k) = zero;
      kh_surf(i, k) = zero;
      tke_nl(i, k) = zero;
    }

  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int i = ii; i <= seg_end(ii); ++i) {
      int k = ntml(i) + 1;
      if (!coupled(i) && fb_surf(i) >= zero) {
        const double zeta_s_fac = (one - zeta_s(i)) * (one - zeta_s(i));
        double sf_term = a_ent_1 * fmax2(zero, ((one - zeta_s_fac) * bflux_surf(i) + zeta_s_fac * bflux_surf_sat(i)));
        double sf_shear_term = a_ent_shr * v_s(i) * v_s(i) * v_s(i) * rho_mix(i, k) / zh(i);
        const double zeta_r_sq = zeta_r(i) * zeta_r(i);
        const double ir_term = (bt_top(i) * zeta_r_sq + btt_top(i) * (one - zeta_r_sq)) * a_ent_1 * df_top_over_cp(i);
        double evap_term;
        if (db_top(i) > zero) {
          const double zr = std::sqrt(zc(i) / zh(i));
          evap_term = a_ent_2 * rho_mix(i, k) * chi_s_top(i) * chi_s_top(i) * zr * zr * zr * db_top_cld(i) * std::sqrt(zh(i) * db_top(i));
        } else {
          evap_term = zero;
        }
        v_sum(i) = frpow((sf_term + sf_shear_term + ir_term + evap_term) * zh(i) / (a_ent_1 * rho_mix(i, k)), one_third);
        v_top(i) = frpow((ir_term + evap_term) * zh(i) / (a_ent_1 * rho_mix(i, k)), one_third);
        if (db_top(i) > zero) {
          const double dz_inv = fmin2(v_sum(i) * v_sum(i) / db_top(i), 100.0);
          const double l_rad = 15.0 * fmax2(one, 200.0 / (zc(i) + rbl_eps));
          double alpha_t = one - std::exp(-one_half * dz_inv / l_rad);
          alpha_t = alpha_t + br_fback(i) * (one - alpha_t);
          const double dr_term = btc_top(i) * alpha_t * df_top_over_cp(i);
          const double zil_corr = c_t * frpow((sf_term + sf_shear_term + ir_term + evap_term) / (rho_mix(i, k) * std::sqrt(zh(i))), two_thirds);
          rho_we_sml(i) = (sf_term + sf_shear_term + ir_term + evap_term + dr_term) / (db_top(i) + zil_corr);
          const double rhokh_ent = rho_we_sml(i) / rdz(i, k);
          const double frac_top = v_top(i) / (v_top(i) + w_h_top(i) + rbl_eps);
          bool l_apply_surf_ent;
          if (l_use_sml_dsc_fixes) l_apply_surf_ent = !((kprof_cu == buoy_integ || kprof_cu == buoy_integ_low) && cumulus(i));
          else l_apply_surf_ent = true;
          if (l_apply_surf_ent) {
            rhokh_surf_ent(i) = fmax2(rhokh_ent * (one - frac_top), zero);
            rhokm_surf_ent(i) = prandtl_top(i) * rhokh_surf_ent(i) * rdz(i, k) * (z_uv(i, k) - z_uv(i, k - 1)) * rho_wet_tq(i, k - 1) / rho_mix(i, k);
          }
          rhokh_top_ent(i) = rhokh_ent * frac_top;
          rhokm_top_ent(i) = 0.75 * rhokh_top_ent(i) * rdz(i, k) * (z_uv(i, k) - z_uv(i, k - 1)) * rho_wet_tq(i, k - 1) / rho_mix(i, k);
        }
      }
      if (ntdsc(i) > 0) {
        k = ntdsc(i) + 1;
        double sf_term, sf_shear_term;
        if (coupled(i)) {
          const double zeta_s_fac = (one - zeta_s(i)) * (one - zeta_s(i));
          sf_term = a_ent_1 * fmax2(zero, ((one - zeta_s_fac) * bflux_surf(i) + zeta_s_fac * bflux_surf_sat(i)));
          if (fb_surf(i) >= zero) sf_shear_term = a_ent_shr * v_s(i) * v_s(i) * v_s(i) * rho_mix(i, k) / zhsc(i);
          else sf_shear_term = zero;
          if (entr_smooth_dec == on || entr_smooth_dec == entr_taper_zh) {
            sf_term = sf_term * svl_diff_frac(i);
            sf_shear_term = sf_shear_term * svl_diff_frac(i);
          }
        } else {
          sf_term = zero;
          sf_shear_term = zero;
        }
        const double zeta_r_sq = zeta_r_dsc(i) * zeta_r_dsc(i);
        const double ir_term = (bt_dsct(i) * zeta_r_sq + btt_dsct(i) * (one - zeta_r_sq)) * a_ent_1 * df_dsct_over_cp(i);
        double evap_term;
        if (db_dsct(i) > zero) {
          const double zr = std::sqrt(zc_dsc(i) / dscdepth(i));
          evap_term = a_ent_2 * rho_mix(i, k) * chi_s_dsct(i) * chi_s_dsct(i) * zr * zr * zr * db_dsct_cld(i) * std::sqrt(dscdepth(i) * db_dsct(i));
        } else {
          evap_term = zero;
        }
        v_sum_dsc(i) = frpow((sf_term + sf_shear_term + ir_term + evap_term) * dscdepth(i) / (a_ent_1 * rho_mix(i, k)), one_third);
        v_top_dsc(i) = frpow((ir_term + evap_term) * dscdepth(i) / (a_ent_1 * rho_mix(i, k)), one_third);
        if (db_dsct(i) > zero) {
          const double dz_inv = fmin2(v_sum_dsc(i) * v_sum_dsc(i) / db_dsct(i), 100.0);
          const double l_rad = 15.0 * fmax2(one, 200.0 / (zc_dsc(i) + one));
          double alpha_t = one - std::exp(-one_half * dz_inv / l_rad);
          alpha_t = alpha_t + br_fback_dsc(i) * (one - alpha_t);
          const double dr_term = btc_top(i) * alpha_t * df_dsct_over_cp(i);
          double zil_corr = c_t * frpow((sf_term + sf_shear_term + ir_term + evap_term) / (rho_mix(i, k) * std::sqrt(dscdepth(i))), two_thirds);
          rho_we_dsc(i) = (sf_term + sf_shear_term + ir_term + evap_term + dr_term) / (db_dsct(i) + zil_corr);
          rhokh_dsct_ent(i) = rho_we_dsc(i) / rdz(i, k);
          rhokm_dsct_ent(i) = 0.75 * rhokh_dsct_ent(i) * rdz(i, k) * (z_uv(i, k) - z_uv(i, k - 1)) * rho_wet_tq(i, k - 1) / rho_mix(i, k);
          if (improved_tke_diag && coupled(i) && rho_we_dsc(i) > zero) {
            zil_corr = c_t * frpow((ir_term + evap_term) / (rho_mix(i, k) * std::sqrt(dscdepth(i))), two_thirds);
            const double rho_we_dsc_no_surf = (ir_term + evap_term + dr_term) / (db_dsct(i) + zil_corr);
            rhokm_dsct_top_ent(i) = rhokm_dsct_ent(i) * (rho_we_dsc_no_surf / rho_we_dsc(i));
          }
        }
      }
    }

  for (int i = 1; i <= n; ++i) {
    if (dsc(i) && v_top_dsc(i) <= zero) {
      dsc_removed(i) = 1;
      dsc(i) = 0;
      ntdsc(i) = 0;
      zhsc(i) = zero;
      zc_dsc(i) = zero;
      dscdepth(i) = zero;
      coupled(i) = 0;
    }
  }

  // model_type /= single column
  A1<double> z_top_lim(1, n), z_inv(1, n), zwb0(1, n), wbp_int(1, n), wbn_int(1, n), wb_surf_int(1, n),
      wb_dzrad_int(1, n), dzrad(1, n), tothf_zi(1, n), totqf_zi(1, n), dec_thres(1, n), z_cbase(1, n), cf_ml(1, n),
      v_ktop(1, n), v_ksum(1, n), df_ctop(1, n), dsl(1, n), dqw(1, n), ft_nt_dscb(1, n), fq_nt_dscb(1, n), zsml_top(1, n),
      zsml_base(1, n);
  A1<int> kstatus(1, n), kwb0(1, n), ntop(1, n), ksurf(1, n), test_well_mixed(1, n), ksurf_iterate(1, n),
      ktop_iterate(1, n);
  for (int i = 1; i <= n; ++i) {
    zsml_top(i) = zh(i);
    zsml_base(i) = 0.1 * zh(i);
    zdsc_base(i) = 0.1 * zhsc(i);
    z_top_lim(i) = zero;
    z_inv(i) = zero;
    zwb0(i) = zero;
    wbp_int(i) = zero;
    wbn_int(i) = zero;
    wb_surf_int(i) = zero;
    wb_dzrad_int(i) = zero;
    dzrad(i) = 100.0;
    tothf_zi(i) = zero;
    totqf_zi(i) = zero;
    kstatus(i) = 1;
    kwb0(i) = 2;
    ntop(i) = -1;
    ksurf(i) = 1;
    dec_thres(i) = dec_thres_cloud;
  }
  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int k = 2; k <= bl_levels; ++k)
      for (int i = ii; i <= seg_end(ii); ++i)
        if (z_tq(i, k - 1) < 0.1 * zh(i)) ksurf(i) = k;

  for (int i = 1; i <= n; ++i) {
    test_well_mixed(i) = 0;
    ksurf_iterate(i) = 0;
    ktop_iterate(i) = 0;
    if (ntdsc(i) > 2) ktop_iterate(i) = 1;
  }

  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int i = ii; i <= seg_end(ii); ++i) {
      if (bflux_surf(i) > zero) {
        if (ntdsc(i) > 2) {
          test_well_mixed(i) = 1;
          z_inv(i) = zhsc(i);
          z_cbase(i) = z_inv(i) - zc_dsc(i);
          cf_ml(i) = cf_dsc(i);
          v_ktop(i) = v_top_dsc(i);
          v_ksum(i) = v_sum_dsc(i);
          df_ctop(i) = df_dsct_over_cp(i);
          rho_we(i) = rho_we_dsc(i);
          dsl(i) = dsl_dsc(i);
          dqw(i) = dqw_dsc(i);
          tothf_zi(i) = -rho_we(i) * dsl(i) + ft_nt_zhsc(i);
          totqf_zi(i) = -rho_we(i) * dqw(i) + fq_nt_zhsc(i);
          ntop(i) = ntdsc(i);
        } else if (!dsc(i) && !cumulus(i) && ntml(i) > 2) {
          if (std::fabs(zc(i)) < rbl_eps) dec_thres(i) = dec_thres_clear;
          test_well_mixed(i) = 1;
          z_inv(i) = zh(i);
          z_cbase(i) = z_inv(i) - zc(i);
          cf_ml(i) = cf_sml(i);
          v_ktop(i) = v_top(i);
          v_ksum(i) = v_sum(i);
          df_ctop(i) = df_top_over_cp(i);
          rho_we(i) = rho_we_sml(i);
          dsl(i) = dsl_sml(i);
          dqw(i) = dqw_sml(i);
          tothf_zi(i) = -rho_we(i) * dsl(i) + ft_nt_zh(i);
          totqf_zi(i) = -rho_we(i) * dqw(i) + fq_nt_zh(i);
          ntop(i) = ntml(i);
        }
      }
    }

  A2<double> db_ga_dry_n(1, n, 2, bl_levels), db_ga_cld_n(1, n, 2, bl_levels);
  A1<double> ga_fac(1, n);
  if (l_converge_ga) {
    // gradient adjustment terms consistent with zh = z_inv
    for (int i = 1; i <= n; ++i) {
      if (test_well_mixed(i)) ga_fac(i) = zh_prev(i) / z_inv(i);
      else ga_fac(i) = one;
    }
    for (int k = 2; k <= bl_levels; ++k)
      for (int i = 1; i <= n; ++i) {
        db_ga_dry_n(i, k) = db_noga_dry(i, k) + (db_ga_dry(i, k) - db_noga_dry(i, k)) * ga_fac(i);
        db_ga_cld_n(i, k) = db_noga_cld(i, k) + (db_ga_cld(i, k) - db_noga_cld(i, k)) * ga_fac(i);
      }
  } else {
    for (int k = 2; k <= bl_levels; ++k)
      for (int i = 1; i <= n; ++i) {
        db_ga_dry_n(i, k) = db_ga_dry(i, k);
        db_ga_cld_n(i, k) = db_ga_cld(i, k);
      }
  }

  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int k = 2; k <= bl_levels; ++k)
      for (int i = ii; i <= seg_end(ii); ++i)
        if (kstatus(i)) {
          if ((db_ga_dry_n(i, k) <= zero) || (k >= ntml(i))) {
            kstatus(i) = 0;
            kwb0(i) = k;
          }
        }

  // radiatively-cooled cloud-top layer: set ntop, dzrad (and dsl, dqw under dzrad_1p5dz) for point i
  auto dzrad_layer = [&](int i, int kfloor) {
    if (dzrad_disc_opt == dzrad_ntm1) {
      ntop(i) = ntop(i) - 1;
      if (ntop(i) > kfloor) {
        while (z_tq(i, ntop(i)) > z_inv(i) - dzrad(i) && z_tq(i, ntop(i) - 1) > z_inv(i) - z_cbase(i)) {
          ntop(i) = ntop(i) - 1;
          if (ntop(i) == kfloor) break;
        }
      }
      dzrad(i) = z_inv(i) - z_tq(i, ntop(i));
    } else if (dzrad_disc_opt == dzrad_1p5dz) {
      const int k_inv = ntop(i);
      double interp, z_pr;
      if (z_inv(i) < z_tq(i, k_inv + 1)) {
        interp = (z_inv(i) - z_uv(i, k_inv + 1)) / (z_tq(i, k_inv + 1) - z_uv(i, k_inv + 1));
        z_pr = (one - interp) * z_tq(i, k_inv - 1) + interp * z_uv(i, k_inv);
      } else {
        interp = (z_inv(i) - z_tq(i, k_inv + 1)) / (z_uv(i, k_inv + 2) - z_tq(i, k_inv + 1));
        z_pr = (one - interp) * z_uv(i, k_inv) + interp * z_tq(i, k_inv);
      }
      z_pr = fmin2(z_pr, fmax2(z_inv(i) - dzrad(i), z_cbase(i)));
      z_pr = fmax2(z_pr, z_tq(i, 1));
      while (z_tq(i, ntop(i) - 1) > z_pr) ntop(i) = ntop(i) - 1;
      dzrad(i) = z_inv(i) - z_pr;
      interp = (z_pr - z_tq(i, ntop(i) - 1)) / (z_tq(i, ntop(i)) - z_tq(i, ntop(i) - 1));
      dsl(i) = dsl(i) + sl(i, k_inv) - (one - interp) * sl(i, ntop(i) - 1) - interp * sl(i, ntop(i));
      dqw(i) = dqw(i) + qw(i, k_inv) - (one - interp) * qw(i, ntop(i) - 1) - interp * qw(i, ntop(i));
    }
  };

  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int i = ii; i <= seg_end(ii); ++i) {
      if (test_well_mixed(i)) {
        dzrad(i) = 100.0;
        dzrad_layer(i, 2);
        const double wsl_dzrad_int = dzrad(i) * (0.66 * df_ctop(i) - rho_we(i) * dsl(i));
        const double wqw_dzrad_int = -dzrad(i) * rho_we(i) * dqw(i);
        wb_dzrad_int(i) = wsl_dzrad_int * ((one - cf_ml(i)) * btm(i, ntop(i) + 1) + cf_ml(i) * btm_cld(i, ntop(i) + 1)) +
                          wqw_dzrad_int * ((one - cf_ml(i)) * bqm(i, ntop(i) + 1) + cf_ml(i) * bqm_cld(i, ntop(i) + 1));
        wb_dzrad_int(i) = g * wb_dzrad_int(i);
        wb_dzrad_int(i) = fmax2(zero, wb_dzrad_int(i));
        wbp_int(i) = wbp_int(i) + wb_dzrad_int(i);
      } else {
        wb_dzrad_int(i) = -one;
      }
    }

  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int i = ii; i <= seg_end(ii); ++i) {
      if (test_well_mixed(i)) {
        if (kwb0(i) == ntml(i)) {
          zwb0(i) = zh(i);
        } else if (kwb0(i) == 2) {
          zwb0(i) = z_uv(i, 2);
        } else {
          const int k = kwb0(i);
          double db_ratio = db_ga_dry_n(i, k - 1) / (db_ga_dry_n(i, k - 1) - db_ga_dry_n(i, k));
          db_ratio = fmax2(zero, db_ratio);
          zwb0(i) = z_uv(i, k - 1) + db_ratio * (z_uv(i, k) - z_uv(i, k - 1));
        }
        wb_surf_int(i) = bflux_surf(i) * z_tq(i, ksurf(i)) * (one - z_tq(i, ksurf(i)) / (2.0 * zwb0(i)));
        wb_surf_int(i) = fmax2(rbl_eps, wb_surf_int(i));
      } else {
        wb_surf_int(i) = rbl_eps;
      }
      wbp_int(i) = wbp_int(i) + wb_surf_int(i);
    }

  A1<double> khtop(1, n), khsurf(1, n), zinv_pr(1, n);
  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int k = 2; k <= bl_levels - 1; ++k)
      for (int i = ii; i <= seg_end(ii); ++i) {
        if (test_well_mixed(i)) {
          const double zb_ktop = 0.1 * z_inv(i);
          zinv_pr(i) = z_inv(i) - zb_ktop;
          if ((k >= ksurf(i) + 1) && (k <= ntop(i))) {
            khtop(i) = zero;
            khsurf(i) = zero;
            double z_pr = z_uv(i, k) - zb_ktop;
            if (z_pr > zero && z_pr < zinv_pr(i)) {
              const double z_ratio = z_pr / zinv_pr(i);
              // flux_grad /= LockWhelan2006
              khtop(i) = g1 * vkman * rho_mix(i, k) * v_ktop(i) * (frpow(fmax2(one - z_ratio, zero), 0.8)) * z_pr * z_ratio;
            }
            z_pr = z_uv(i, k);
            if (z_pr < z_inv(i)) {
              khsurf(i) = vkman * rho_mix(i, k) * w_h_top(i) * z_pr * (one - z_pr / z_inv(i)) * (one - z_pr / z_inv(i));
            }
            double wb_scld, wb_cld;
            if (z_tq(i, k) <= z_cbase(i)) {
              wb_scld = khsurf(i) * db_ga_dry_n(i, k) + khtop(i) * db_noga_dry(i, k);
              wb_cld = zero;
            } else if (z_tq(i, k - 1) >= z_cbase(i)) {
              wb_cld = (khsurf(i) * db_ga_cld_n(i, k) + khtop(i) * db_noga_cld(i, k));
              wb_scld = zero;
            } else {
              wb_scld = khsurf(i) * db_ga_dry_n(i, k) + khtop(i) * db_noga_dry(i, k);
              wb_cld = (khsurf(i) * db_ga_cld_n(i, k) + khtop(i) * db_noga_cld(i, k));
              const double cld_frac = (z_tq(i, k) - z_cbase(i)) / (z_tq(i, k) - z_tq(i, k - 1));
              wb_cld = cld_frac * wb_cld;
              wb_scld = (one - cld_frac) * wb_scld;
            }
            if (dzrad_disc_opt == dzrad_1p5dz && k == ntop(i)) {
              const double interp = (z_inv(i) - dzrad(i) - z_tq(i, k - 1)) / (z_tq(i, k) - z_tq(i, k - 1));
              wb_cld = wb_cld * interp;
              wb_scld = wb_scld * interp;
            }
            if (wb_cld >= zero) wbp_int(i) = wbp_int(i) + wb_cld;
            else wbn_int(i) = wbn_int(i) - wb_cld;
            if (wb_scld >= zero) wbp_int(i) = wbp_int(i) + wb_scld;
            else wbn_int(i) = wbn_int(i) - wb_scld;
          }
        }
      }

  A1<double> wb_ratio(1, n), z_bot_lim(1, n), z_inc(1, n);
  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int i = ii; i <= seg_end(ii); ++i) {
      if (test_well_mixed(i)) {
        wb_ratio(i) = wbn_int(i) / wbp_int(i);
        if (wb_ratio(i) <= dec_thres(i)) {
          ksurf_iterate(i) = 0;
          ktop_iterate(i) = 0;
          if (dsc(i)) {
            dsc_removed(i) = 2;
            if (db_top(i) > zero && db_dsct(i) > 0.01) {
              rhokh_surf_ent(i) = rhokh_surf_ent(i) * (rho_mix(i, ntdsc(i) + 1) * db_top(i) * rdz(i, ntml(i) + 1)) /
                                  (rho_mix(i, ntml(i) + 1) * db_dsct(i) * rdz(i, ntdsc(i) + 1));
              rhokm_surf_ent(i) = rhokm_surf_ent(i) * (rho_wet_tq(i, ntdsc(i)) * db_top(i) * rdz(i, ntml(i) + 1)) /
                                  (rho_wet_tq(i, ntml(i)) * db_dsct(i) * rdz(i, ntdsc(i) + 1));
            }
            rhokh_top_ent(i) = rhokh_dsct_ent(i);
            rhokm_top_ent(i) = rhokm_dsct_ent(i);
            zh(i) = zhsc(i);
            ntml(i) = ntdsc(i);
            v_top(i) = v_top_dsc(i);
            zsml_base(i) = 0.1 * zh(i);
            zc(i) = zc_dsc(i);
            zhsc(i) = zero;
            ntdsc(i) = 0;
            v_top_dsc(i) = zero;
            zdsc_base(i) = zero;
            zc_dsc(i) = zero;
            ft_nt_zh(i) = ft_nt_zhsc(i);
            ft_nt_zhsc(i) = zero;
            fq_nt_zh(i) = fq_nt_zhsc(i);
            fq_nt_zhsc(i) = zero;
            dsc(i) = 0;
            dzh(i) = rmdi;
            cumulus(i) = 0;
            coupled(i) = 0;
          }
        } else {
          if (l_use_sml_dsc_fixes) {
            if (dsc(i)) {
              // existing DSC layer confirmed not to be merged with the SML
              if (cumulus(i) && (kprof_cu == buoy_integ || kprof_cu == buoy_integ_low)) {
                ksurf_iterate(i) = 1;
                dec_thres(i) = dec_thres_cu;
              }
            } else {
              // splitting a new DSC off the SML
              ktop_iterate(i) = 1;
              if (!cumulus(i) || kprof_cu == buoy_integ || kprof_cu == buoy_integ_low) {
                ksurf_iterate(i) = 1;
                if (cumulus(i)) dec_thres(i) = dec_thres_cu;
              }
            }
          } else {
            if (!cumulus(i) || kprof_cu == buoy_integ || kprof_cu == buoy_integ_low) ksurf_iterate(i) = 1;
            if (cumulus(i) && (kprof_cu == buoy_integ || kprof_cu == buoy_integ_low)) dec_thres(i) = dec_thres_cu;
            ktop_iterate(i) = 1;
          }
          if (!dsc(i)) {
            if (v_top(i) <= zero) {
              ktop_iterate(i) = 0;
              z_top_lim(i) = zh(i);
            } else {
              dsc(i) = 1;
              coupled(i) = 1;
              ntdsc(i) = ntml(i);
              zhsc(i) = zh(i);
              zc_dsc(i) = zc(i);
              v_top_dsc(i) = v_top(i);
              if (l_use_sml_dsc_fixes) {
                // SML-top entrainment flux off while using buoyancy-flux integration to find a new zh
                v_top(i) = zero;
                svl_diff_frac(i) = one;
              }
              v_sum_dsc(i) = v_sum(i);
              ft_nt_zhsc(i) = ft_nt_zh(i);
              fq_nt_zhsc(i) = fq_nt_zh(i);
              rhokh_dsct_ent(i) = rhokh_top_ent(i) + rhokh_surf_ent(i);
              rhokh_top_ent(i) = zero;
              rhokh_surf_ent(i) = zero;
              if (improved_tke_diag) rhokm_dsct_top_ent(i) = rhokm_top_ent(i);
              rhokm_dsct_ent(i) = rhokm_top_ent(i) + rhokm_surf_ent(i);
              rhokm_top_ent(i) = zero;
              rhokm_surf_ent(i) = zero;
            }
          }
        }
      }
    }

  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int i = ii; i <= seg_end(ii); ++i) {
      if (ksurf_iterate(i)) {
        z_bot_lim(i) = z_uv(i, ksurf(i) + 1) + 0.1 * (z_uv(i, ksurf(i) + 2) - z_uv(i, ksurf(i) + 1));
        if (l_converge_ga) {
          z_top_lim(i) = fmax2(z_top_lim(i), fmax2(z_bot_lim(i), zhsc(i)));
          if (cumulus(i)) z_cbase(i) = z_top_lim(i);
          else z_cbase(i) = zhsc(i) - zc_dsc(i);
        } else {
          z_top_lim(i) = fmax2(z_top_lim(i), fmax2(z_bot_lim(i), zhsc(i) - dzrad(i)));
          z_cbase(i) = zhsc(i) - zc_dsc(i);
        }
        z_inc(i) = (z_top_lim(i) - z_bot_lim(i)) / double(n_steps);
        zsml_top(i) = z_bot_lim(i);
        wb_ratio(i) = dec_thres(i) - one;
      }
    }

  if (kprof_cu == buoy_integ || kprof_cu == buoy_integ_low) {
    double lcl_fac = one;
    if (kprof_cu == buoy_integ_low) lcl_fac = one_half;
    for (int ii = 1; ii <= n; ii += bl_seg)
      for (int i = ii; i <= seg_end(ii); ++i) {
        if (cumulus(i) && !dsc(i) && !ksurf_iterate(i)) {
          ksurf_iterate(i) = 1;
          dec_thres(i) = dec_thres_cu;
          z_bot_lim(i) = lcl_fac * z_lcl(i);
          z_top_lim(i) = z_lcl(i) + 1000.0;
          ntop(i) = ntml(i);
          while (z_uv(i, ntop(i) + 1) <= z_top_lim(i) && ntop(i) + 1 < bl_levels - 2) ntop(i) = ntop(i) + 1;
          z_top_lim(i) = z_uv(i, ntop(i));
          z_cbase(i) = z_top_lim(i);
          z_inc(i) = (z_top_lim(i) - z_bot_lim(i)) / double(n_steps);
          zsml_top(i) = z_bot_lim(i);
          wb_ratio(i) = dec_thres(i) - one;
        }
      }
  }

  A1<int> ind_todo(1, n), up(1, n), to_do(1, n);
  for (int i = 1; i <= n; ++i) {
    const int l = i;
    ind_todo(l) = l;
    up(l) = 1;
    to_do(l) = ksurf_iterate(i) ? 1 : 0;
  }
  int c_len = n;
  A1<int> ind_todo_i(1, n), todo_inner(1, n), ntml_new(1, n), status_ntml(1, n);
  for (int n_sweep = 1; n_sweep <= num_sweeps_bflux; ++n_sweep) {
    excfnl_cci(c_len, to_do, ind_todo);
    int c_len_i = c_len;
    for (int ic = 1; ic <= c_len_i; ++ic) {
      todo_inner(ic) = to_do(ic);
      ind_todo_i(ic) = ind_todo(ic);
    }
    for (int ns = 1; ns <= n_steps; ++ns) {
      excfnl_compin(up, wb_ratio, dec_thres, 1, c_len_i, ind_todo_i, todo_inner);
      for (int ic = 1; ic <= c_len_i; ++ic) {
        const int i1 = ind_todo_i(ic);
        zsml_top(i1) = zsml_top(i1) + z_inc(i1);
        ga_fac(i1) = zh_prev(i1) / zsml_top(i1);
        wb_surf_int(i1) = bflux_surf(i1) * z_tq(i1, ksurf(i1)) * (one - z_tq(i1, ksurf(i1)) / (2.0 * zsml_top(i1)));
        wb_surf_int(i1) = fmax2(rbl_eps, wb_surf_int(i1));
        wbp_int(i1) = wb_surf_int(i1);
        wbn_int(i1) = zero;
        z_inv(i1) = zsml_top(i1);
      }
      for (int jj = 1; jj <= c_len_i; jj += bl_seg) {
        const int jend = (jj + bl_seg - 1) < c_len_i ? (jj + bl_seg - 1) : c_len_i;
        for (int k = 2; k <= bl_levels - 1; ++k) {
          for (int ic = jj; ic <= jend; ++ic) {
            const int i1 = ind_todo_i(ic);
            if (k >= ksurf(i1) + 1 && k <= ntop(i1)) {
              if (l_converge_ga) {
                // updated gradient-adjusted db is non-adjusted value + ga_fac times the original adjustment
                db_ga_dry_n(i1, k) = db_noga_dry(i1, k) + (db_ga_dry(i1, k) - db_noga_dry(i1, k)) * ga_fac(i1);
                db_ga_cld_n(i1, k) = db_noga_cld(i1, k) + (db_ga_cld(i1, k) - db_noga_cld(i1, k)) * ga_fac(i1);
              }
              const double z_pr = z_uv(i1, k);
              if (z_pr < z_inv(i1)) {
                if (l_use_sml_dsc_fixes)
                  kh_surf(i1, k) = vkman * rho_mix(i1, k) * w_h_top(i1) * z_pr * (one - z_pr / z_inv(i1)) * (one - z_pr / z_inv(i1));
                else
                  kh_surf(i1, k) = w_h_top(i1) * z_pr * (one - z_pr / z_inv(i1)) * (one - z_pr / z_inv(i1));
              } else {
                kh_surf(i1, k) = zero;
              }
              double wb_scld, wb_cld;
              if (z_cbase(i1) > z_tq(i1, k)) {
                wb_scld = kh_surf(i1, k) * db_ga_dry_n(i1, k);
                wb_cld = zero;
              } else if (z_cbase(i1) < z_tq(i1, k - 1)) {
                wb_cld = kh_surf(i1, k) * db_ga_cld_n(i1, k);
                wb_scld = zero;
              } else {
                const double cld_frac = (z_tq(i1, k) - z_cbase(i1)) / (z_tq(i1, k) - z_tq(i1, k - 1));
                wb_cld = cld_frac * kh_surf(i1, k) * db_ga_cld_n(i1, k);
                wb_scld = (one - cld_frac) * kh_surf(i1, k) * db_ga_dry_n(i1, k);
              }
              if (wb_cld >= zero) wbp_int(i1) = wbp_int(i1) + wb_cld;
              else wbn_int(i1) = wbn_int(i1) - wb_cld;
              if (wb_scld >= zero) wbp_int(i1) = wbp_int(i1) + wb_scld;
              else wbn_int(i1) = wbn_int(i1) - wb_scld;
            }
          }
        }
        for (int ic = jj; ic <= jend; ++ic) {
          const int i1 = ind_todo_i(ic);
          wb_ratio(i1) = wbn_int(i1) / wbp_int(i1);
        }
      }
    }
    for (int ic = 1; ic <= c_len; ++ic) {
      const int l = ind_todo(ic);
      const int i1 = l;
      z_inc(i1) = z_inc(i1) / double(n_steps + 1);
      if ((up(l) == 1 && wb_ratio(i1) >= dec_thres(i1)) || (up(l) == 0 && wb_ratio(i1) <= dec_thres(i1))) {
        up(l) = 1 - up(l);
        z_inc(i1) = -z_inc(i1);
      } else if (zsml_top(i1) >= z_top_lim(i1) - one) {
        to_do(ic) = 0;
        zsml_top(i1) = z_top_lim(i1);
      } else if (zsml_top(i1) <= z_bot_lim(i1) + one) {
        to_do(ic) = 0;
        zsml_top(i1) = z_bot_lim(i1);
      }
    }
  }

  for (int ii = 1; ii <= n; ii += bl_seg) {
    for (int i = ii; i <= seg_end(ii); ++i) {
      ntml_new(i) = 2;
      status_ntml(i) = 1;
    }
    for (int k = 2; k <= bl_levels - 2; ++k)
      for (int i = ii; i <= seg_end(ii); ++i) {
        if (ksurf_iterate(i) && status_ntml(i)) {
          if (z_uv(i, k + 1) < zsml_top(i)) ntml_new(i) = k + 1;
          else status_ntml(i) = 0;
          if (dsc(i)) {
            ntml(i) = ntdsc(i) < ntml_new(i) - 1 ? ntdsc(i) : ntml_new(i) - 1;
            zh(i) = fmin2(zhsc(i), zsml_top(i));
          } else if (!status_ntml(i)) {
            if (kprof_cu == buoy_integ_low) {
              ntml(i) = ntml_new(i) - 1;
              zh(i) = zsml_top(i);
            } else {
              ntml(i) = ntml(i) > ntml_new(i) - 1 ? ntml(i) : ntml_new(i) - 1;
              zh(i) = fmax2(zh(i), zsml_top(i));
            }
          }
        }
      }
  }

  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int i = ii; i <= seg_end(ii); ++i) {
      if (ktop_iterate(i)) {
        z_bot_lim(i) = 0.1 * zh(i);
        z_top_lim(i) = zhsc(i) - dzrad(i);
        if (cumulus(i) && !l_converge_ga) z_bot_lim(i) = fmin2(zh(i), z_top_lim(i));
        z_cbase(i) = zhsc(i) - zc_dsc(i);
        z_inc(i) = (z_top_lim(i) - z_bot_lim(i)) / double(n_steps);
        zdsc_base(i) = z_bot_lim(i);
        if (l_reset_dec_thres) dec_thres(i) = dec_thres_cloud;
        wb_ratio(i) = dec_thres(i) + one;
      }
    }

  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int i = ii; i <= seg_end(ii); ++i) {
      if (ktop_iterate(i) && wb_dzrad_int(i) < zero) {
        z_inv(i) = zhsc(i);
        z_cbase(i) = z_inv(i) - zc_dsc(i);
        cf_ml(i) = cf_dsc(i);
        df_ctop(i) = df_dsct_over_cp(i);
        rho_we(i) = rho_we_dsc(i);
        dsl(i) = dsl_dsc(i);
        dqw(i) = dqw_dsc(i);
        tothf_zi(i) = -rho_we(i) * dsl(i) + ft_nt_zhsc(i);
        totqf_zi(i) = -rho_we(i) * dqw(i) + fq_nt_zhsc(i);
        ntop(i) = ntdsc(i);
        dzrad(i) = 100.0;
        dzrad_layer(i, 1);
        const double wsl_dzrad_int = dzrad(i) * (0.66 * df_ctop(i) - rho_we(i) * dsl(i));
        const double wqw_dzrad_int = -dzrad(i) * rho_we(i) * dqw(i);
        wb_dzrad_int(i) = wsl_dzrad_int * ((one - cf_ml(i)) * btm(i, ntop(i) + 1) + cf_ml(i) * btm_cld(i, ntop(i) + 1)) +
                          wqw_dzrad_int * ((one - cf_ml(i)) * bqm(i, ntop(i) + 1) + cf_ml(i) * bqm_cld(i, ntop(i) + 1));
        wb_dzrad_int(i) = g * wb_dzrad_int(i);
        wb_dzrad_int(i) = fmax2(zero, wb_dzrad_int(i));
      }
      wb_dzrad_int(i) = fmax2(rbl_eps, wb_dzrad_int(i));
    }

  A1<int> scbase(1, n);
  for (int i = 1; i <= n; ++i) {
    const int l = i;
    ind_todo(l) = l;
    up(l) = 1;
    to_do(l) = ktop_iterate(i) ? 1 : 0;
  }
  c_len = n;
  for (int n_sweep = 1; n_sweep <= num_sweeps_bflux; ++n_sweep) {
    excfnl_cci(c_len, to_do, ind_todo);
    int c_len_i = c_len;
    for (int ic = 1; ic <= c_len_i; ++ic) {
      todo_inner(ic) = to_do(ic);
      ind_todo_i(ic) = ind_todo(ic);
    }
    for (int ns = 1; ns <= n_steps; ++ns) {
      excfnl_compin(up, wb_ratio, dec_thres, 2, c_len_i, ind_todo_i, todo_inner);
      for (int ic = 1; ic <= c_len_i; ++ic) {
        const int i1 = ind_todo_i(ic);
        zdsc_base(i1) = zdsc_base(i1) + z_inc(i1);
        scbase(i1) = 1;
        ft_nt_dscb(i1) = zero;
        fq_nt_dscb(i1) = zero;
        wbn_int(i1) = zero;
        wbp_int(i1) = wb_dzrad_int(i1);
        if (ksurf_iterate(i1) && zdsc_base(i1) < zsml_top(i1)) {
          wbp_int(i1) = wbp_int(i1) + wb_surf_int(i1);
          wbn_int(i1) = zero;
        }
        zinv_pr(i1) = zhsc(i1) - zdsc_base(i1);
      }
      for (int jj = 1; jj <= c_len_i; jj += bl_seg) {
        const int jend = (jj + bl_seg - 1) < c_len_i ? (jj + bl_seg - 1) : c_len_i;
        for (int k = 2; k <= bl_levels - 1; ++k) {
          for (int ic = jj; ic <= jend; ++ic) {
            const int i1 = ind_todo_i(ic);
            if ((k >= ksurf(i1) + 1) && (k <= ntop(i1))) {
              khtop(i1) = zero;
              const double z_pr = z_uv(i1, k) - zdsc_base(i1);
              if (z_pr > zero && z_pr < zinv_pr(i1)) {
                const double z_ratio = z_pr / zinv_pr(i1);
                khtop(i1) = g1 * vkman * rho_mix(i1, k) * v_top_dsc(i1) * (frpow(fmax2(one - z_ratio, zero), 0.8)) * z_pr * z_ratio;
              }
              khsurf(i1) = zero;
              if (zdsc_base(i1) < zsml_top(i1)) khsurf(i1) = kh_surf(i1, k);
              double wb_scld, wb_cld;
              if (z_tq(i1, k) <= z_cbase(i1)) {
                wb_scld = khsurf(i1) * db_ga_dry_n(i1, k) + khtop(i1) * db_noga_dry(i1, k);
                wb_cld = zero;
              } else if (z_tq(i1, k - 1) >= z_cbase(i1)) {
                wb_cld = (khsurf(i1) * db_ga_cld_n(i1, k) + khtop(i1) * db_noga_cld(i1, k));
                wb_scld = zero;
              } else {
                wb_scld = khsurf(i1) * db_ga_dry_n(i1, k) + khtop(i1) * db_noga_dry(i1, k);
                wb_cld = (khsurf(i1) * db_ga_cld_n(i1, k) + khtop(i1) * db_noga_cld(i1, k));
                const double cld_frac = (z_tq(i1, k) - z_cbase(i1)) / (z_tq(i1, k) - z_tq(i1, k - 1));
                wb_cld = cld_frac * wb_cld;
                wb_scld = (one - cld_frac) * wb_scld;
              }
              if (dzrad_disc_opt == dzrad_1p5dz && k == ntop(i1)) {
                const double interp = (zhsc(i1) - dzrad(i1) - z_tq(i1, k - 1)) / (z_tq(i1, k) - z_tq(i1, k - 1));
                wb_cld = wb_cld * interp;
                wb_scld = wb_scld * interp;
              }
              if (wb_cld >= zero) wbp_int(i1) = wbp_int(i1) + wb_cld;
              else wbn_int(i1) = wbn_int(i1) - wb_cld;
              if (wb_scld >= zero) wbp_int(i1) = wbp_int(i1) + wb_scld;
              else wbn_int(i1) = wbn_int(i1) - wb_scld;
            }
          }
        }
      }
      for (int ic = 1; ic <= c_len_i; ++ic) {
        const int i1 = ind_todo_i(ic);
        wb_ratio(i1) = wbn_int(i1) / wbp_int(i1);
      }
    }
    for (int ic = 1; ic <= c_len; ++ic) {
      const int l = ind_todo(ic);
      const int i1 = l;
      z_inc(i1) = z_inc(i1) / double(n_steps + 1);
      if ((up(l) == 1 && wb_ratio(i1) <= dec_thres(i1)) || (up(l) == 0 && wb_ratio(i1) >= dec_thres(i1))) {
        up(l) = 1 - up(l);
        z_inc(i1) = -z_inc(i1);
      } else {
        if (l_use_sml_dsc_fixes) {
          if (zdsc_base(i1) >= z_top_lim(i1) - one) {
            to_do(ic) = 0;
            zdsc_base(i1) = z_top_lim(i1);
          } else if (zdsc_base(i1) <= z_bot_lim(i1) + one) {
            to_do(ic) = 0;
            zdsc_base(i1) = z_bot_lim(i1);
          }
        } else {
          if (zdsc_base(i1) >= z_top_lim(i1) - one || zdsc_base(i1) <= z_bot_lim(i1) + one) to_do(ic) = 0;
        }
      }
    }
  }

  if (entr_smooth_dec == on || entr_smooth_dec == entr_taper_zh) {
    for (int i = 1; i <= n; ++i) {
      if (cumulus(i) || (dsc(i) && zdsc_base(i) < zh(i))) {
        zsml_base(i) = zh(i);
        v_top(i) = zero;
      } else {
        zsml_base(i) = 0.1 * zh(i);
      }
    }
  } else {
    for (int i = 1; i <= n; ++i) {
      if (cumulus(i) || coupled(i)) {
        zsml_base(i) = zh(i);
        v_top(i) = zero;
      } else {
        zsml_base(i) = 0.1 * zh(i);
      }
    }
  }

  for (int i = 1; i <= n; ++i) {
    zsml_top(i) = zh(i);
    if (bl_res_inv != off && dzh(i) > zero) zsml_top(i) = zh(i) + dzh(i);
  }
  if (kprof_cu == klcl_entr) throw std::runtime_error("excf_nl_9c: kprof_cu klcl_entr not ported");

  A1<double> kh_top_factor(1, n), km_top_factor(1, n), scdepth(1, n), kh_sct_factor(1, n), km_sct_factor(1, n),
      kh_dsct_factor(1, n), km_dsct_factor(1, n), km_dsct_factor_top(1, n);
  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int i = ii; i <= seg_end(ii); ++i) {
      int k = ntml(i) + 1;
      kh_top_factor(i) = fmax2(0.7, one - std::sqrt(rhokh_surf_ent(i) / (rho_mix(i, k) * w_h_top(i) * vkman * zh(i))));
      km_top_factor(i) = fmax2(0.7, one - std::sqrt(rhokm_surf_ent(i) / (rho_wet_tq(i, k - 1) * w_m_top(i) * vkman * zh(i))));
      scdepth(i) = zh(i) - zsml_base(i);
      double factor = g1 * rho_mix(i, k) * v_top(i) * vkman * scdepth(i);
      if (factor > zero) kh_sct_factor(i) = one - frpow(rhokh_top_ent(i) / factor, 1.25);
      else kh_sct_factor(i) = one;
      factor = g1 * rho_wet_tq(i, k - 1) * v_top(i) * vkman * scdepth(i) * 0.75;
      if (factor > zero) km_sct_factor(i) = one - frpow(rhokm_top_ent(i) / factor, 1.25);
      else km_sct_factor(i) = one;
      if (ntdsc(i) > 0) {
        k = ntdsc(i) + 1;
        dscdepth(i) = zhsc(i) - zdsc_base(i);
        factor = g1 * rho_mix(i, k) * v_top_dsc(i) * vkman * dscdepth(i);
        if (factor > zero) kh_dsct_factor(i) = one - frpow(rhokh_dsct_ent(i) / factor, 1.25);
        else kh_dsct_factor(i) = one;
        factor = 0.75 * g1 * rho_wet_tq(i, k - 1) * v_top_dsc(i) * vkman * dscdepth(i);
        if (factor > zero) km_dsct_factor(i) = one - frpow(rhokm_dsct_ent(i) / factor, 1.25);
        else km_dsct_factor(i) = one;
        if (improved_tke_diag && coupled(i)) {
          if (factor > zero) km_dsct_factor_top(i) = one - frpow(rhokm_dsct_top_ent(i) / factor, 1.25);
          else km_dsct_factor_top(i) = one;
        }
      }
    }

  for (int i = 1; i <= n; ++i) {
    scbase(i) = 0;
    nbdsc(i) = 0;
  }
  {
    const double c_tke = 1.33 / (vkman * g1);
    for (int ii = 1; ii <= n; ii += bl_seg)
      for (int k = 2; k <= bl_levels; ++k)
        for (int i = ii; i <= seg_end(ii); ++i) {
          const double zk_uv = z_uv(i, k);
          const double zk_tq = z_tq(i, k - 1);
          if (zk_uv < zh(i) && zk_uv > zsml_base(i)) {
            const double z_pr = zk_uv - zsml_base(i);
            const double zh_pr = zh(i) - zsml_base(i);
            const double z_ratio = z_pr / zh_pr;
            rhokh_top(i, k) = rho_mix(i, k) * v_top(i) * g1 * vkman * (frpow(fmax2(one - kh_sct_factor(i) * z_ratio, zero), 0.8)) * z_pr * z_ratio;
          }
          if (zk_tq < zh(i) && zk_tq > zsml_base(i)) {
            const double z_pr = zk_tq - zsml_base(i);
            const double zh_pr = zh(i) - zsml_base(i);
            rhokm_top(i, k) = 0.75 * rho_wet_tq(i, k - 1) * v_top(i) * g1 * vkman *
                              (frpow(fmax2(one - km_sct_factor(i) * z_pr / zh_pr, zero), 0.8)) * z_pr * z_pr / zh_pr;
            if (BL_diag.l_tke) tke_nl(i, k) = rhokm_top(i, k) * c_tke * v_top(i) / zh(i);
          }
          if (zk_uv < zhsc(i) && zk_uv > zdsc_base(i)) {
            if (!scbase(i)) {
              scbase(i) = 1;
              nbdsc(i) = k;
            }
            const double z_pr = zk_uv - zdsc_base(i);
            const double zh_pr = zhsc(i) - zdsc_base(i);
            const double z_ratio = z_pr / zh_pr;
            rhokh_top(i, k) = rhokh_top(i, k) + rho_mix(i, k) * v_top_dsc(i) * g1 * vkman *
                                                    (frpow(fmax2(one - kh_dsct_factor(i) * z_ratio, zero), 0.8)) * z_pr * z_ratio;
          }
          if (zk_tq < zhsc(i) && zk_tq > zdsc_base(i)) {
            const double z_pr = zk_tq - zdsc_base(i);
            const double zh_pr = zhsc(i) - zdsc_base(i);
            const double rhokm_dsct = 0.75 * rho_wet_tq(i, k - 1) * v_top_dsc(i) * g1 * vkman *
                                      (frpow(fmax2(one - km_dsct_factor(i) * z_pr / zh_pr, zero), 0.8)) * z_pr * z_pr / zh_pr;
            if (BL_diag.l_tke) {
              double factor;
              if (improved_tke_diag && coupled(i))
                factor = frpow(fmax2(one - km_dsct_factor(i) * z_pr / zh_pr, zero) / fmax2(one - km_dsct_factor_top(i) * z_pr / zh_pr, rbl_eps), 0.8);
              else
                factor = one;
              tke_nl(i, k) = tke_nl(i, k) + factor * rhokm_dsct * c_tke * v_top_dsc(i) / dscdepth(i);
            }
            rhokm_top(i, k) = rhokm_top(i, k) + rhokm_dsct;
          }
        }
  }

  if (flux_grad == LockWhelan2006) throw std::runtime_error("excf_nl_9c: flux_grad LockWhelan2006 not ported");
  {
    // flux_grad == Locketal2000
    const double c_ws2 = 0.25, pr_neut = 0.75, pr_conv = 0.375;
    const double c_tke = 1.33 / (vkman * frpow(c_ws2, two_thirds));
    for (int ii = 1; ii <= n; ii += bl_seg)
      for (int k = 2; k <= bl_levels; ++k)
        for (int i = ii; i <= seg_end(ii); ++i) {
          const double zk_uv = z_uv(i, k);
          const double zk_tq = z_tq(i, k - 1);
          if (fb_surf(i) >= zero) {
            double w_s_cubed_uv, w_s_cubed_tq;
            if (zk_uv <= 0.1 * zh(i)) {
              w_s_cubed_uv = 10.0 * c_ws2 * zk_uv * fb_surf(i);
            } else {
              if (coupled(i)) {
                if (entr_smooth_dec == entr_taper_zh)
                  w_s_cubed_uv = c_ws2 * (svl_diff_frac(i) * zhsc(i) + (one - svl_diff_frac(i)) * zh(i)) * fb_surf(i);
                else
                  w_s_cubed_uv = c_ws2 * zhsc(i) * fb_surf(i);
              } else {
                w_s_cubed_uv = c_ws2 * zh(i) * fb_surf(i);
              }
            }
            if (zk_tq <= 0.1 * zh(i)) {
              w_s_cubed_tq = 10.0 * c_ws2 * zk_tq * fb_surf(i);
            } else {
              if (coupled(i)) {
                if (entr_smooth_dec == entr_taper_zh)
                  w_s_cubed_tq = c_ws2 * (svl_diff_frac(i) * zhsc(i) + (one - svl_diff_frac(i)) * zh(i)) * fb_surf(i);
                else
                  w_s_cubed_tq = c_ws2 * zhsc(i) * fb_surf(i);
              } else {
                w_s_cubed_tq = c_ws2 * zh(i) * fb_surf(i);
              }
            }
            const double w_m_uv = frpow(v_s(i) * v_s(i) * v_s(i) + w_s_cubed_uv, one_third);
            const double w_m_tq = frpow(v_s(i) * v_s(i) * v_s(i) + w_s_cubed_tq, one_third);
            v_s_dbl(i) = v_s(i);
            const double prandtl_l =
                pr_neut * (v_s_dbl(i) * v_s_dbl(i) * v_s_dbl(i) * v_s_dbl(i) + (one / (c_ws2 * 25.0)) * w_s_cubed_uv * w_m_uv) /
                (v_s_dbl(i) * v_s_dbl(i) * v_s_dbl(i) * v_s_dbl(i) + (one / (c_ws2 * 25.0)) * (pr_neut / pr_conv) * w_s_cubed_uv * w_m_uv);
            const double w_h_uv = w_m_uv / prandtl_l;
            if (zk_uv < zh(i)) {
              rhokh(i, k) = rho_mix(i, k) * w_h_uv * vkman * zk_uv * (one - kh_top_factor(i) * (zk_uv / zh(i))) *
                            (one - kh_top_factor(i) * (zk_uv / zh(i)));
            }
            if (zk_tq < zh(i)) {
              rhokm(i, k) = rho_wet_tq(i, k - 1) * w_m_tq * vkman * zk_tq * (one - km_top_factor(i) * (zk_tq / zh(i))) *
                            (one - km_top_factor(i) * (zk_tq / zh(i)));
              if (BL_diag.l_tke) tke_nl(i, k) = tke_nl(i, k) + rhokm(i, k) * c_tke * w_m_tq / zh(i);
            }
          }
        }
  }

  if (ng_stress == BrownGrant97 || ng_stress == BrownGrant97_limited || ng_stress == BrownGrant97_original) {
    for (int ii = 1; ii <= n; ii += bl_seg)
      for (int k = 2; k <= bl_levels; ++k)
        for (int i = ii; i <= seg_end(ii); ++i) {
          const double zk_tq = z_tq(i, k - 1);
          if (fb_surf(i) > zero && zk_tq < zh(i)) {
            bool ng_stress_calculate = false;
            double z_pr = 0.0, zh_pr = 1.0;
            if (ng_stress == BrownGrant97 || ng_stress == BrownGrant97_limited) {
              if (zk_tq > 0.1 * zh(i)) {
                z_pr = zk_tq - 0.1 * zh(i);
                zh_pr = 0.9 * zh(i);
                ng_stress_calculate = true;
              }
            } else if (ng_stress == BrownGrant97_original) {
              z_pr = zk_tq;
              zh_pr = zh(i);
              ng_stress_calculate = true;
            }
            if (ng_stress_calculate) {
              double wstar3;
              if (coupled(i)) {
                if (entr_smooth_dec == entr_taper_zh) wstar3 = (svl_diff_frac(i) * zhsc(i) + (one - svl_diff_frac(i)) * zh(i)) * fb_surf(i);
                else wstar3 = zhsc(i) * fb_surf(i);
              } else {
                wstar3 = zh(i) * fb_surf(i);
              }
              const double w_m_hb_3 = v_s(i) * v_s(i) * v_s(i) + 0.6 * wstar3;
              f_ngstress(i, k) = (rho_wet_tq(i, k - 1) / rhostar_gb(i)) * s_m * (a_ngs * wstar3 / w_m_hb_3) * (z_pr / zh_pr) *
                                 (one - (z_pr / zh_pr)) * (one - (z_pr / zh_pr));
            }
          }
        }
  }
}

}  // namespace lfric::physics
