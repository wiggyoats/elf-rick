// kmkhz_9c (UM boundary_layer/kmkhz_9c.f90), ported for the lfric_atm BOMEX configuration
// (Kprof, flux_grad = Locketal2000, sc_diag_opt = any, l_new_kcloudtop, no water tracers,
// model_type /= single column). Other options throw.
#include "science/physics_schemes/um/kmkhz_9c.hpp"

#include <cfloat>
#include <cmath>
#include <stdexcept>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/excf_nl_9c.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/conversions_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/level_heights_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"
#include "science/physics_schemes/um/modules/tuning_segments_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics {

void kmkhz_9c(int n, int bl_levels, BLDiag& BL_diag, V2<double> p, V2<double> rho_wet_tq, V2<double> rho_mix,
              V2<double> rho_mix_tq, V2<double> t, V2<double> q, V2<double> qcl, V2<double> qcf, V2<double> cf,
              V2<double> qw, V2<double> tl, V2<double> dzl, V2<double> rdz, V2<double> z_tq, V2<double> z_uv,
              V3<double> rad_hr, V3<double> micro_tends, V2<double> bt, V2<double> bq, V2<double> btm, V2<double> bqm,
              V2<double> dqsdt, V2<double> btm_cld, V2<double> bqm_cld, V2<double> a_qs, V2<double> a_qsm,
              V2<double> a_dqsdtm, V1<double> v_s, V1<double> fb_surf, V1<double> rhostar_gb, V1<int> ntpar,
              V1<double> zh_prev, V1<double> zhpar, V1<double> z_lcl, double zmaxb_for_dsc, double zmaxt_for_dsc,
              V1<int> l_shallow, V2<double> ftl, V2<double> fqw, V1<double> zh, V1<double> dzh, V1<int> cumulus,
              V1<int> ntml, V2<double> w, V2<double> etadot, V1<double> t1_sd, V1<double> q1_sd, V2<double> rhokm,
              V2<double> rhokh, V2<double> rhokm_top, V2<double> rhokh_top, V1<double> zhsc, V1<double> zdsc_base,
              V1<int> unstable, V1<int> dsc, V1<int> coupled, V1<int> sml_disc_inv, V1<int> dsc_disc_inv,
              V1<int> ntdsc, V1<int> nbdsc, V2<double> f_ngstress, V2<double> tke_nl, V1<double> grad_t_adj,
              V1<double> grad_q_adj, V2<double> rhof2, V2<double> rhofsc, V2<double> ft_nt, V2<double> fq_nt,
              V1<double> ft_nt_dscb, V1<double> fq_nt_dscb, V1<double> tothf_zh, V1<double> tothf_zhsc,
              V1<double> totqf_zh, V1<double> totqf_zhsc, V1<int> kent, V2<double> we_lim, V2<double> t_frac_tr,
              V2<double> zrzi_tr, V1<int> kent_dsc, V2<double> we_lim_dsc, V2<double> t_frac_dsc_tr,
              V2<double> zrzi_dsc_tr, V1<int> k_plume) {
  using namespace bl_option_mod;
  using namespace planet_constants_mod;
  using water_constants_mod::tm;
  using conversions_mod::pi;
  using cv_run_mod::l_param_conv;
  const double timestep = timestep_mod::timestep;
  (void)zhpar;
  constexpr double max_svl_grad = 1.0e-3, ct_resid = 200.0, svl_coup_max = one, svl_coup = one_half, dfsw_frac = 0.35,
                   fgf = zero;
  if (!gen_phys_inputs_mod::l_mr_physics) throw std::runtime_error("kmkhz_9c: l_mr_physics false not ported");
  if (flux_grad != Locketal2000) throw std::runtime_error("kmkhz_9c: flux_grad option not ported");
  (void)bt; (void)bq; (void)a_qs;
  // ---- locals (all uninitialised unless set below) ----
  A1<double> bflux_surf(1, n), bflux_surf_sat(1, n), db_top(1, n), db_dsct(1, n), df_top_over_cp(1, n),
      df_dsct_over_cp(1, n), env_svl_km1(1, n), qcl_ic_top(1, n), qcf_ic_top(1, n), bt_top(1, n), bt_dsct(1, n),
      btt_top(1, n), btt_dsct(1, n), btc_top(1, n), db_top_cld(1, n), db_dsct_cld(1, n), cld_factor(1, n),
      cld_factor_dsc(1, n), chi_s_top(1, n), chi_s_dsct(1, n), zeta_s(1, n), zeta_r(1, n), zeta_r_dsc(1, n), zc(1, n),
      zc_dsc(1, n), z_cld(1, n), z_cld_dsc(1, n), dscdepth(1, n), d_siems(1, n), d_siems_dsc(1, n), br_fback(1, n),
      br_fback_dsc(1, n), tv1_sd(1, n), ft_nt_zh(1, n), ft_nt_zhsc(1, n), fq_nt_zh(1, n), fq_nt_zhsc(1, n),
      df_inv_sml(1, n), df_inv_dsc(1, n), cf_sml(1, n), cf_dsc(1, n), z_cf_base(1, n), z_ctop(1, n), dqw_sml(1, n),
      dsl_sml(1, n), dqw_dsc(1, n), dsl_dsc(1, n), rhokh_surf_ent(1, n), rhokh_top_ent(1, n), rhokh_dsct_ent(1, n),
      we_parm(1, n), we_dsc_parm(1, n), we_rho(1, n), we_rho_dsc(1, n), w_ls(1, n), w_ls_dsc(1, n), zh_np1(1, n),
      zhsc_np1(1, n), zh_frac(1, n), zhsc_frac(1, n), zrzi(1, n), zrzi_dsc(1, n), t_frac(1, n), t_frac_dsc(1, n),
      svl_diff_frac(1, n), dsldz(1, n), cf_for_wb(1, n), grad_t_adj_inv_rdz(1, n), grad_q_adj_inv_rdz(1, n),
      rht_max(1, n);
  A1<int> k_cloud_top(1, n), k_cloud_dsct(1, n), ntml_save(1, n), ntml_prev(1, n), k_cbase(1, n), dsc_removed(1, n),
      k_level(1, n), res_inv(1, n), cloud_base(1, n), dsc_save(1, n), moisten(1, n);
  A2<double> qs(1, n, 1, bl_levels), cfl(1, n, 1, bl_levels), cff(1, n, 1, bl_levels), dqcldz(1, n, 1, bl_levels),
      dqcfdz(1, n, 1, bl_levels), sls_inc(1, n, 1, bl_levels), qls_inc(1, n, 1, bl_levels),
      df_over_cp(1, n, 1, bl_levels), dflw_over_cp(1, n, 1, bl_levels), dfsw_over_cp(1, n, 1, bl_levels),
      svl(1, n, 1, bl_levels), sl(1, n, 1, bl_levels), z_top(1, n, 1, bl_levels), w_grad(1, n, 1, bl_levels),
      db_ga_dry(1, n, 2, bl_levels), db_noga_dry(1, n, 2, bl_levels), db_ga_cld(1, n, 2, bl_levels),
      db_noga_cld(1, n, 2, bl_levels), frad(1, n, 1, bl_levels + 1), frad_lw(1, n, 1, bl_levels + 1),
      frad_sw(1, n, 1, bl_levels + 1);
  A2<int> w_nonmono(1, n, 1, bl_levels);
  // dfmic(i,k,2), dfsubs(i,k,2), fmic(i,k,2), fsubs(i,k,2): index (i, k + (m-1)*nk) with nk the level count
  const int nk1 = bl_levels, nk2 = bl_levels + 1;
  A2<double> dfmic(1, n, 1, 2 * nk1), dfsubs(1, n, 1, 2 * nk1), fmic(1, n, 1, 2 * nk2), fsubs(1, n, 1, 2 * nk2);
  auto DFMIC = [&](int i, int k, int m) -> double& { return dfmic(i, k + (m - 1) * nk1); };
  auto DFSUBS = [&](int i, int k, int m) -> double& { return dfsubs(i, k + (m - 1) * nk1); };
  auto FMIC = [&](int i, int k, int m) -> double& { return fmic(i, k + (m - 1) * nk2); };
  auto FSUBS = [&](int i, int k, int m) -> double& { return fsubs(i, k + (m - 1) * nk2); };
  double sl_plume = uninit_value<double>(), qw_plume = uninit_value<double>();
  // ---- 11. "explicit" entrainment fluxes of SL and QW ----
  const double dz_disc_min = one_half * timestep * 1.0e-4;
  (void)dz_disc_min;
  const int bl_seg = tuning_segments_mod::bl_segment_size;
  auto seg_end = [&](int ii) { return (ii + bl_seg - 1) < n ? (ii + bl_seg - 1) : n; };

  for (int ii = 1; ii <= n; ii += bl_seg) {
    for (int i = ii; i <= seg_end(ii); ++i) ntml_prev(i) = 1;
    for (int k = 1; k <= bl_levels - 1; ++k)
      for (int i = ii; i <= seg_end(ii); ++i) {
        z_top(i, k) = z_uv(i, k + 1);
        if (zh_prev(i) >= z_uv(i, k + 1)) ntml_prev(i) = k;
      }
    for (int i = ii; i <= seg_end(ii); ++i) z_top(i, bl_levels) = z_uv(i, bl_levels) + dzl(i, bl_levels);
  }

  for (int k = 1; k <= bl_levels; ++k)
    for (int i = 1; i <= n; ++i) {
      sl(i, k) = tl(i, k) + grcp * z_tq(i, k);
      svl(i, k) = sl(i, k) * (one + c_virtual * qw(i, k));
    }

  // l_mr_physics; l_noice_in_turb: qsat with respect to liquid water only
  if (l_noice_in_turb) {
    for (int k = 1; k <= bl_levels; ++k) qsat_wat_mix(&qs(1, k), &t(1, k), &p(1, k), n);
  } else {
    for (int k = 1; k <= bl_levels; ++k) qsat_mix(&qs(1, k), &t(1, k), &p(1, k), n);
  }

  for (int k = 1; k <= bl_levels; ++k) {
    const int km = k - 1 > 1 ? k - 1 : 1;
    const int kp = bl_levels < k + 1 ? bl_levels : k + 1;
    for (int i = 1; i <= n; ++i) {
      w_grad(i, k) = (w(i, k) - w(i, km)) * rdz(i, k);
      const double w_curv_nm = w(i, kp) - 2.0 * w(i, k) + w(i, km);
      const double w_del_nm = w(i, kp) - w(i, km);
      w_nonmono(i, k) = 0;
      if (std::fabs(w_curv_nm) > std::fabs(w_del_nm)) w_nonmono(i, k) = 1;
      sls_inc(i, k) = zero;
      qls_inc(i, k) = zero;
    }
  }

  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int k = 2; k <= bl_levels - 1; ++k)
      for (int i = ii; i <= seg_end(ii); ++i) {
        if (etadot(i, k) < -DBL_MIN && etadot(i, k - 1) < -DBL_MIN) {
          const double w_curv = (w_grad(i, k + 1) - w_grad(i, k)) / dzl(i, k);
          if (std::fabs(w_curv) > 1.0e-6 && w_nonmono(i, k) == 1) {
            sls_inc(i, k - 1) = zero;
            qls_inc(i, k - 1) = zero;
            etadot(i, k - 1) = zero;
            etadot(i, k) = zero;
            etadot(i, k + 1) = zero;
            w(i, k - 1) = zero;
            w(i, k) = zero;
            w(i, k + 1) = zero;
          } else {
            const double r_d_eta = 1.0 / (level_heights_mod::eta_theta_levels[k + 1] - level_heights_mod::eta_theta_levels[k]);
            sls_inc(i, k) = -etadot(i, k) * r_d_eta * (sl(i, k + 1) - sl(i, k));
            qls_inc(i, k) = -etadot(i, k) * r_d_eta * (qw(i, k + 1) - qw(i, k));
          }
        }
      }

  for (int i = 1; i <= n; ++i) {
    frad(i, 1) = zero;
    frad_lw(i, 1) = zero;
    frad_sw(i, 1) = zero;
    FSUBS(i, 1, 1) = zero;
    FSUBS(i, 1, 2) = zero;
    FMIC(i, 1, 1) = zero;
    FMIC(i, 1, 2) = zero;
    ft_nt(i, 1) = zero;
    fq_nt(i, 1) = zero;
  }

  for (int k = 1; k <= bl_levels; ++k) {
    const int kp = k + 1;
    for (int i = 1; i <= n; ++i) {
      const double rho_dz = rho_mix_tq(i, k) * dzl(i, k);
      dflw_over_cp(i, k) = -rad_hr(i, 1, k) * rho_dz;
      dfsw_over_cp(i, k) = -rad_hr(i, 2, k) * rho_dz;
      df_over_cp(i, k) = dflw_over_cp(i, k) + dfsw_over_cp(i, k);
      DFMIC(i, k, 1) = -micro_tends(i, 1, k) * rho_dz;
      DFMIC(i, k, 2) = -micro_tends(i, 2, k) * rho_dz;
      DFSUBS(i, k, 1) = -sls_inc(i, k) * rho_dz;
      DFSUBS(i, k, 2) = -qls_inc(i, k) * rho_dz;
      frad(i, kp) = frad(i, k) + df_over_cp(i, k);
      frad_lw(i, kp) = frad_lw(i, k) + dflw_over_cp(i, k);
      frad_sw(i, kp) = frad_sw(i, k) + dfsw_over_cp(i, k);
      FSUBS(i, kp, 1) = FSUBS(i, k, 1) + DFSUBS(i, k, 1);
      FSUBS(i, kp, 2) = FSUBS(i, k, 2) + DFSUBS(i, k, 2);
      FMIC(i, kp, 1) = FMIC(i, k, 1) + DFMIC(i, k, 1);
      FMIC(i, kp, 2) = FMIC(i, k, 2) + DFMIC(i, k, 2);
      ft_nt(i, kp) = frad(i, kp) + FMIC(i, kp, 1) + FSUBS(i, kp, 1);
      fq_nt(i, kp) = FMIC(i, kp, 2) + FSUBS(i, kp, 2);
    }
  }

  for (int ii = 1; ii <= n; ii += bl_seg) {
    for (int i = ii; i <= seg_end(ii); ++i) {
      unstable(i) = fb_surf(i) > zero;
      k_plume(i) = -1;
    }
    for (int k = 1; k <= bl_levels - 1; ++k)
      for (int i = ii; i <= seg_end(ii); ++i) {
        if (unstable(i)) {
          const double z_surf = 0.1 * zh_prev(i);
          if (z_tq(i, k) >= z_surf && k_plume(i) == -1) k_plume(i) = k;
          if (svl(i, k + 1) >= svl(i, k) && k_plume(i) == -1) k_plume(i) = k;
        }
      }
    for (int i = ii; i <= seg_end(ii); ++i)
      if (k_plume(i) == -1) k_plume(i) = 1;
  }

  for (int i = 1; i <= n; ++i) {
    cloud_base(i) = 0;
    dsc(i) = 0;
    coupled(i) = 0;
    zhsc(i) = zero;
    ntdsc(i) = 0;
  }

  if (!(sc_diag_opt == sc_diag_all_rh_max)) {
    for (int ii = 1; ii <= n; ii += bl_seg)
      for (int k = 3; k <= bl_levels - 1; ++k)
        for (int i = ii; i <= seg_end(ii); ++i) {
          if (!cumulus(i) && z_tq(i, k) < zmaxb_for_dsc && k > ntml(i) + 1 && cf(i, k) > sc_cftol && !cloud_base(i) &&
              !dsc(i))
            cloud_base(i) = 1;
          if (cloud_base(i) && !dsc(i) && cf(i, k + 1) < sc_cftol && z_tq(i, k) < zmaxt_for_dsc) {
            cloud_base(i) = 0;
            if ((svl(i, k) - svl(i, k - 1)) / (z_tq(i, k) - z_tq(i, k - 1)) < max_svl_grad) {
              dsc(i) = 1;
              ntdsc(i) = k;
              zhsc(i) = z_uv(i, ntdsc(i) + 1);
            } else if ((svl(i, k - 1) - svl(i, k - 2)) / (z_tq(i, k - 1) - z_tq(i, k - 2)) < max_svl_grad) {
              sl_plume = tl(i, k - 1) + grcp * z_tq(i, k - 1);
              qw_plume = qw(i, k - 1);
              double q_liq_parc, q_liq_env, t_parc;
              if (t(i, k) > tm) {
                q_liq_parc = fmax2(zero, (qw_plume - qs(i, k) - dqsdt(i, k) * (sl_plume - grcp * z_tq(i, k) - t(i, k))) * a_qs(i, k));
                q_liq_env = fmax2(zero, (qw(i, k) - qs(i, k) - dqsdt(i, k) * (tl(i, k) - t(i, k))) * a_qs(i, k));
                q_liq_parc = q_liq_parc + qcl(i, k) + qcf(i, k) - q_liq_env;
                t_parc = sl_plume - grcp * z_tq(i, k) + lcrcp * q_liq_parc;
              } else {
                q_liq_parc = fmax2(zero, (qw_plume - qs(i, k) - dqsdt(i, k) * (sl_plume - grcp * z_tq(i, k) - t(i, k))) * a_qs(i, k));
                q_liq_env = fmax2(zero, (qw(i, k) - qs(i, k) - dqsdt(i, k) * (tl(i, k) - t(i, k))) * a_qs(i, k));
                q_liq_parc = q_liq_parc + qcl(i, k) + qcf(i, k) - q_liq_env;
                t_parc = sl_plume - grcp * z_tq(i, k) + lsrcp * q_liq_parc;
              }
              const double q_vap_parc = qw_plume - q_liq_parc;
              const double t_dens_parc = t_parc * (one + c_virtual * q_vap_parc - q_liq_parc);
              const double t_dens_env = t(i, k) * (one + c_virtual * q(i, k) - qcl(i, k) - qcf(i, k));
              env_svl_km1(i) = t(i, k - 1) * (one + c_virtual * q(i, k - 1) - qcl(i, k - 1) - qcf(i, k - 1)) + grcp * z_tq(i, k - 1);
              const double dpar_bydz = (t_dens_parc + grcp * z_tq(i, k) - env_svl_km1(i)) / (z_tq(i, k) - z_tq(i, k - 1));
              const double denv_bydz = (t_dens_env + grcp * z_tq(i, k) - env_svl_km1(i)) / (z_tq(i, k) - z_tq(i, k - 1));
              if (denv_bydz > 1.25 * dpar_bydz) {
                if (k >= ntml(i) + 3) {
                  ntdsc(i) = k - 1;
                  zhsc(i) = z_uv(i, ntdsc(i) + 1);
                  dsc(i) = 1;
                }
              } else {
                ntdsc(i) = k;
                zhsc(i) = z_uv(i, ntdsc(i) + 1);
                dsc(i) = 1;
              }
            }
          }
        }
  }

  if (sc_diag_opt == sc_diag_cu_rh_max || sc_diag_opt == sc_diag_all_rh_max) {
    // Sc-top from the max total-water RH method
    for (int i = 1; i <= n; ++i) rht_max(i) = zero;
    double rht_k = uninit_value<double>(), rht_kp1 = uninit_value<double>(), rht_kp2 = uninit_value<double>();
    for (int k = 1; k <= bl_levels - 1; ++k)
      for (int i = 1; i <= n; ++i) {
        if ((cumulus(i) && z_tq(i, k) > z_lcl(i)) ||
            (sc_diag_opt == sc_diag_all_rh_max && !cumulus(i) && k > ntml(i) + 1)) {
          if (cf(i, k) > sc_cftol && z_tq(i, k) < zmaxt_for_dsc) {
            qsat_wat_mix(&rht_k, &tl(i, k), &p(i, k), 1);
            qsat_wat_mix(&rht_kp1, &tl(i, k + 1), &p(i, k + 1), 1);
            rht_k = qw(i, k) / rht_k;
            rht_kp1 = qw(i, k + 1) / rht_kp1;
            if (rht_k > rht_max(i) && rht_k > rht_kp1) {
              ntdsc(i) = k;
              rht_max(i) = rht_k;
            }
          }
        }
      }
    for (int i = 1; i <= n; ++i) {
      if (ntdsc(i) > 0 && !dsc(i)) {
        dsc(i) = 1;
        const int k = ntdsc(i);
        const int kp2 = (k + 2) < bl_levels ? (k + 2) : bl_levels;
        rht_k = rht_max(i);
        qsat_wat_mix(&rht_kp1, &tl(i, k + 1), &p(i, k + 1), 1);
        qsat_wat_mix(&rht_kp2, &tl(i, kp2), &p(i, kp2), 1);
        rht_kp1 = qw(i, k + 1) / rht_kp1;
        rht_kp2 = qw(i, kp2) / rht_kp2;
        if (rht_kp2 < rht_kp1) {
          const double interp = (rht_kp1 - rht_kp2) / (rht_k - rht_kp2);
          zhsc(i) = (one - interp) * z_uv(i, k + 1) + interp * z_uv(i, kp2);
        } else {
          zhsc(i) = z_uv(i, k + 1);
        }
      }
    }
  } else
  if (sc_diag_opt == sc_diag_cu_relax) {
    // diagnosed simply if significant cloud fraction at zhpar below the height threshold zmaxt_for_dsc
    for (int i = 1; i <= n; ++i) {
      const int k = ntpar(i);
      if (cumulus(i) && k < bl_levels) {
        if (z_tq(i, k) < zmaxt_for_dsc &&
            (fmax2(fmax2(cf(i, k - 1), cf(i, k)), cf(i, k + 1)) > sc_cftol)) {
          dsc(i) = 1;
          zhsc(i) = zhpar(i);
          ntdsc(i) = ntpar(i);
        }
      }
    }
  } else  // sc_diag_opt == sc_diag_orig
  for (int i = 1; i <= n; ++i) {
    if ((l_param_conv && l_shallow(i) && ntpar(i) < bl_levels) || (!l_param_conv && cumulus(i) && ntpar(i) < bl_levels)) {
      if (cf(i, ntpar(i)) > sc_cftol || cf(i, ntpar(i) + 1) > sc_cftol) {
        dsc(i) = 1;
        zhsc(i) = zhpar(i);
        ntdsc(i) = ntpar(i);
      }
    }
  }
  if (l_use_sml_dsc_fixes) {
    // abort any DSC diagnosis higher up if conv_diag diagnosed a SML rising well above cloud-base
    for (int i = 1; i <= n; ++i)
      if (unstable(i) && !cumulus(i) && dsc(i))
        if (zh(i) - z_lcl(i) >= 400.0) {
          dsc(i) = 0;
          ntdsc(i) = 0;
        }
  }

  for (int i = 1; i <= n; ++i) {
    k_cloud_dsct(i) = 0;
    df_dsct_over_cp(i) = zero;
    df_inv_dsc(i) = zero;
  }

  if (!l_new_kcloudtop) throw std::runtime_error("kmkhz_9c: l_new_kcloudtop false not ported");
  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int i = ii; i <= seg_end(ii); ++i) {
      if (dsc(i) && ntdsc(i) + 2 <= bl_levels) {
        const double z_rad_lim = fmax2(z_tq(i, ntdsc(i) + 2) + 0.1, 1.2 * zhsc(i));
        int k = ntml(i) + 2;
        while (z_tq(i, k) < z_rad_lim && k < bl_levels) {
          if (z_tq(i, k) > one_half * zhsc(i) && dflw_over_cp(i, k) > df_dsct_over_cp(i)) {
            k_cloud_dsct(i) = k;
            df_dsct_over_cp(i) = dflw_over_cp(i, k);
          }
          k = k + 1;
        }
        k = k_cloud_dsct(i);
        if (k > 1 && k < bl_levels - 1) {
          if (dflw_over_cp(i, k + 1) < 1.5 * dflw_over_cp(i, k + 2)) k_cloud_dsct(i) = k - 1;
        }
      }
    }
  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int i = ii; i <= seg_end(ii); ++i) {
      k_level(i) = k_cloud_dsct(i);
      if (k_cloud_dsct(i) > 1) {
        const int k_rad_lim = ntml(i) + 1;
        int k = k_cloud_dsct(i) - 1;
        int kl = k > 1 ? k : 1;
        while (k > k_rad_lim && dflw_over_cp(i, kl) > zero && z_tq(i, kl) > one_half * zhsc(i)) {
          k_level(i) = k;
          k = k - 1;
          kl = k > 1 ? k : 1;
        }
      }
    }

  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int i = ii; i <= seg_end(ii); ++i) {
      if (k_cloud_dsct(i) > 0) {
        double dflw_inv = zero, dfsw_inv = zero;
        if (k_cloud_dsct(i) < bl_levels) {
          const int k = k_cloud_dsct(i) + 1;
          if (k < bl_levels) {
            dflw_inv = dflw_over_cp(i, k) - dflw_over_cp(i, k + 1) * dzl(i, k) / dzl(i, k + 1);
            dfsw_inv = dfsw_over_cp(i, k) - dfsw_over_cp(i, k + 1) * dzl(i, k) / dzl(i, k + 1);
          } else {
            dflw_inv = dflw_over_cp(i, k);
            dfsw_inv = dfsw_over_cp(i, k);
          }
          dflw_inv = fmax2(dflw_inv, zero);
          dfsw_inv = fmin2(dfsw_inv, zero);
        }
        df_inv_dsc(i) = dflw_inv + dfsw_inv;
        df_dsct_over_cp(i) = frad_lw(i, k_cloud_dsct(i) + 1) - frad_lw(i, k_level(i)) + dflw_inv;
        const double dfsw_top = frad_sw(i, k_cloud_dsct(i) + 1) - frad_sw(i, k_level(i)) + dfsw_inv;
        df_dsct_over_cp(i) = fmax2(zero, df_dsct_over_cp(i) + dfsw_frac * dfsw_top);
      }
    }
  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int i = ii; i <= seg_end(ii); ++i) {
      nbdsc(i) = ntdsc(i) + 1;
      double svl_plume_i;
      if (dsc(i)) {
        const int k = ntdsc(i);
        const double rho_dz = rho_mix_tq(i, k) * dzl(i, k);
        svl_plume_i = svl(i, k - 1) - ct_resid * dzl(i, k) * df_dsct_over_cp(i) / (50.0 * rho_dz);
      } else {
        svl_plume_i = zero;
      }
      for (int k = (bl_levels - 1 < ntdsc(i) - 1 ? bl_levels - 1 : ntdsc(i) - 1); k >= 1; --k)
        if (svl_plume_i < svl(i, k)) nbdsc(i) = k + 1;
    }

  for (int i = 1; i <= n; ++i) {
    if (cumulus(i) && dsc(i)) nbdsc(i) = nbdsc(i) > ntml(i) + 2 ? nbdsc(i) : ntml(i) + 2;
    if (ntdsc(i) >= 1) {
      if (nbdsc(i) < ntdsc(i) + 1) {
        if (sc_diag_opt == sc_diag_orig || sc_diag_opt == sc_diag_cu_relax) {
          // initial zhsc is normally on rho-level ntdsc+1
          dscdepth(i) = z_uv(i, ntdsc(i) + 1) - z_uv(i, nbdsc(i));
        } else {
          // initial zhsc was interpolated between levels; use accurate zhsc
          dscdepth(i) = zhsc(i) - z_uv(i, nbdsc(i));
        }
      } else {
        if ((sc_diag_opt == sc_diag_orig || sc_diag_opt == sc_diag_cu_relax) && ntdsc(i) == ntpar(i)) {
          dscdepth(i) = dzl(i, ntdsc(i));
        } else {
          dsc(i) = 0;
          ntdsc(i) = 0;
          zhsc(i) = zero;
          df_dsct_over_cp(i) = zero;
          k_cloud_dsct(i) = 0;
          df_inv_dsc(i) = zero;
          dscdepth(i) = zero;
        }
      }
    } else {
      dscdepth(i) = zero;
      dsc(i) = 0;
      zhsc(i) = zero;
      df_dsct_over_cp(i) = zero;
      k_cloud_dsct(i) = 0;
      df_inv_dsc(i) = zero;
    }
  }

  if (entr_smooth_dec == on || entr_smooth_dec == entr_taper_zh) {
    for (int i = 1; i <= n; ++i) {
      coupled(i) = 0;
      svl_diff_frac(i) = zero;
      if (dsc(i)) {
        double svl_diff = zero;
        if (ntdsc(i) >= 2) svl_diff = svl(i, ntdsc(i) - 1) - svl(i, ntml(i));
        if (svl_diff < svl_coup_max) {
          coupled(i) = 1;
          svl_diff_frac(i) = one - fmax2(zero, (svl_diff - svl_coup) / (svl_coup_max - svl_coup));
          if (entr_smooth_dec == entr_taper_zh) dscdepth(i) = svl_diff_frac(i) * zhsc(i) + (one - svl_diff_frac(i)) * dscdepth(i);
          else dscdepth(i) = zhsc(i);
        }
      }
    }
  } else {
    for (int i = 1; i <= n; ++i) {
      coupled(i) = 0;
      svl_diff_frac(i) = zero;
      if (dsc(i) && !cumulus(i)) {
        if (svl(i, ntdsc(i)) - svl(i, ntml(i)) < svl_coup) coupled(i) = 1;
      }
    }
  }

  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int i = ii; i <= seg_end(ii); ++i) {
      sml_disc_inv(i) = 0;
      dsc_disc_inv(i) = 0;
      res_inv(i) = 0;
      if (bl_res_inv != off && !cumulus(i) && dzh(i) > one && ntml(i) + 2 <= bl_levels) {
        if (zh(i) + dzh(i) > z_uv(i, ntml(i) + 2)) res_inv(i) = 1;
      }
      int k = ntml(i);
      dsl_sml(i) = sl(i, k + 1) - sl(i, k);
      dqw_sml(i) = qw(i, k + 1) - qw(i, k);
      if (!cumulus(i) && !coupled(i) && res_inv(i) == 0 && k > 1 && k <= bl_levels - 2) {
        const bool monotonic_inv =
            (svl(i, k + 2) > svl(i, k + 1) && svl(i, k + 1) > svl(i, k)) &&
            (sl(i, k + 2) > sl(i, k + 1) && sl(i, k + 1) > sl(i, k)) &&
            ((qw(i, k + 2) > qw(i, k + 1) && qw(i, k + 1) > qw(i, k)) || (qw(i, k + 2) < qw(i, k + 1) && qw(i, k + 1) < qw(i, k)));
        if (monotonic_inv) {
          double svl_lapse, svl_lapse_base, dz_disc;
          if (k <= bl_levels - 3) {
            svl_lapse = fmax2(zero, (svl(i, k + 3) - svl(i, k + 2)) * rdz(i, k + 3));
            if (svl_lapse > (svl(i, k + 2) - svl(i, k + 1)) * rdz(i, k + 2)) svl_lapse = zero;
          } else {
            svl_lapse = zero;
          }
          if (k >= k_plume(i) + 2) {
            svl_lapse_base = (svl(i, k - 1) - svl(i, k_plume(i))) / (z_tq(i, k - 1) - z_tq(i, k_plume(i)));
            svl_lapse_base = fmax2(zero, svl_lapse_base);
          } else {
            svl_lapse_base = zero;
          }
          const double quad_a = one_half * (svl_lapse - svl_lapse_base);
          const double quad_bm = svl(i, k + 2) - svl(i, k) - svl_lapse * (z_tq(i, k + 2) - z_uv(i, k + 2)) -
                                 svl_lapse_base * (z_uv(i, k + 1) - z_tq(i, k) + dzl(i, k + 1));
          const double quad_c =
              dzl(i, k + 1) * (svl(i, k + 1) - svl(i, k) - svl_lapse_base * (z_uv(i, k + 1) - z_tq(i, k) + one_half * dzl(i, k + 1)));
          if (quad_bm > zero) {
            if (quad_c <= zero) {
              dz_disc = dz_disc_min;
            } else if (quad_bm * quad_bm >= 4.0 * quad_a * quad_c) {
              if (std::fabs(quad_a) >= rbl_eps) dz_disc = (quad_bm - std::sqrt(quad_bm * quad_bm - 4.0 * quad_a * quad_c)) / (2.0 * quad_a);
              else dz_disc = quad_c / quad_bm;
            } else {
              dz_disc = 99999.9;
            }
            if (dz_disc > 0.9 * dzl(i, k + 1)) {
              if (svl(i, k) - svl(i, k - 1) > zero) {
                ntml(i) = ntml(i) - 1;
                k = ntml(i);
                dz_disc = dz_disc_min;
              } else {
                dz_disc = dzl(i, k + 1) - dz_disc_min;
              }
            }
          } else {
            const double dsvl_top = svl(i, k + 2) - svl(i, k);
            dz_disc = dzl(i, k + 1) * (svl(i, k + 1) - svl(i, k)) / dsvl_top;
          }
          zh(i) = z_uv(i, k + 2) - dz_disc;
          sml_disc_inv(i) = 1;
          dz_disc = z_tq(i, k + 2) - zh(i);
          double sl_lapse = zero, qw_lapse = zero;
          if (k <= bl_levels - 3) {
            sl_lapse = fmax2(zero, (sl(i, k + 3) - sl(i, k + 2)) * rdz(i, k + 3));
            qw_lapse = fmin2(zero, (qw(i, k + 3) - qw(i, k + 2)) * rdz(i, k + 3));
          }
          dsl_sml(i) = sl(i, k + 2) - sl(i, k);
          dsl_sml(i) = dsl_sml(i) - fmin2(one_half * dsl_sml(i), sl_lapse * dz_disc);
          if (qw(i, k + 2) < qw(i, k + 1) && qw(i, k + 1) < qw(i, k)) {
            dqw_sml(i) = qw(i, k + 2) - qw(i, k);
            if (dqw_sml(i) < zero) dqw_sml(i) = dqw_sml(i) - fmax2(one_half * dqw_sml(i), qw_lapse * dz_disc);
          } else if (qw(i, k + 2) > qw(i, k + 1) && qw(i, k + 1) > qw(i, k)) {
            dqw_sml(i) = qw(i, k + 2) - qw(i, k);
          }
        }
      }

      if (dsc(i)) {
        k = ntdsc(i);
        dsl_dsc(i) = sl(i, k + 1) - sl(i, k);
        dqw_dsc(i) = qw(i, k + 1) - qw(i, k);
        if (k <= bl_levels - 2) {
          const bool monotonic_inv =
              (svl(i, k + 2) > svl(i, k + 1) && svl(i, k + 1) > svl(i, k)) &&
              (sl(i, k + 2) > sl(i, k + 1) && sl(i, k + 1) > sl(i, k)) &&
              ((qw(i, k + 2) > qw(i, k + 1) && qw(i, k + 1) > qw(i, k)) || (qw(i, k + 2) < qw(i, k + 1) && qw(i, k + 1) < qw(i, k)));
          if (monotonic_inv) {
            double svl_lapse, svl_lapse_base, dz_disc, z_cbase_inv = zero;
            if (sc_diag_opt == sc_diag_cu_rh_max || sc_diag_opt == sc_diag_all_rh_max) {
              // the initial zhsc can be between model-levels; store height of base of DSC layer
              z_cbase_inv = zhsc(i) - dscdepth(i);
            }
            if (k <= bl_levels - 3) {
              svl_lapse = fmax2(zero, (svl(i, k + 3) - svl(i, k + 2)) * rdz(i, k + 3));
              if (svl_lapse > (svl(i, k + 2) - svl(i, k + 1)) * rdz(i, k + 2)) svl_lapse = zero;
            } else {
              svl_lapse = zero;
            }
            if (k >= nbdsc(i) + 2) {
              svl_lapse_base = (svl(i, k - 1) - svl(i, nbdsc(i))) / (z_tq(i, k - 1) - z_tq(i, nbdsc(i)));
              svl_lapse_base = fmax2(zero, svl_lapse_base);
            } else {
              svl_lapse_base = zero;
            }
            const double quad_a = one_half * (svl_lapse - svl_lapse_base);
            const double quad_bm = svl(i, k + 2) - svl(i, k) - svl_lapse * (z_tq(i, k + 2) - z_uv(i, k + 2)) -
                                   svl_lapse_base * (z_uv(i, k + 1) - z_tq(i, k) + dzl(i, k + 1));
            const double quad_c =
                dzl(i, k + 1) * (svl(i, k + 1) - svl(i, k) - svl_lapse_base * (z_uv(i, k + 1) - z_tq(i, k) + one_half * dzl(i, k + 1)));
            if (quad_bm > zero) {
              if (quad_c <= zero) {
                dz_disc = dz_disc_min;
              } else if (quad_bm * quad_bm >= 4.0 * quad_a * quad_c) {
                if (std::fabs(quad_a) >= rbl_eps) dz_disc = (quad_bm - std::sqrt(quad_bm * quad_bm - 4.0 * quad_a * quad_c)) / (2.0 * quad_a);
                else dz_disc = quad_c / quad_bm;
              } else {
                dz_disc = 99999.9;
              }
              if (dz_disc > 0.9 * dzl(i, k + 1)) {
                if (ntdsc(i) == 2) {
                  dz_disc = dzl(i, k + 1);
                } else {
                  if (svl(i, k) - svl(i, k - 1) > zero) {
                    ntdsc(i) = ntdsc(i) - 1;
                    k = ntdsc(i);
                    dz_disc = dz_disc_min;
                    dscdepth(i) = dscdepth(i) - dzl(i, k + 1);
                  } else {
                    dz_disc = dzl(i, k + 1) - dz_disc_min;
                  }
                }
              }
            } else {
              const double dsvl_top = svl(i, k + 2) - svl(i, k);
              dz_disc = dzl(i, k + 1) * (svl(i, k + 1) - svl(i, k)) / dsvl_top;
            }
            zhsc(i) = z_uv(i, k + 2) - dz_disc;
            if (sc_diag_opt == sc_diag_cu_rh_max || sc_diag_opt == sc_diag_all_rh_max)
              dscdepth(i) = zhsc(i) - z_cbase_inv;
            else
              dscdepth(i) = dscdepth(i) + zhsc(i) - z_uv(i, k + 1);
            dsc_disc_inv(i) = 1;
            dz_disc = z_tq(i, k + 2) - zhsc(i);
            double sl_lapse = zero, qw_lapse = zero;
            if (k <= bl_levels - 3) {
              sl_lapse = fmax2(zero, (sl(i, k + 3) - sl(i, k + 2)) * rdz(i, k + 3));
              qw_lapse = fmin2(zero, (qw(i, k + 3) - qw(i, k + 2)) * rdz(i, k + 3));
            }
            dsl_dsc(i) = sl(i, k + 2) - sl(i, k);
            dsl_dsc(i) = dsl_dsc(i) - fmin2(one_half * dsl_dsc(i), sl_lapse * dz_disc);
            if (qw(i, k + 2) < qw(i, k + 1) && qw(i, k + 1) < qw(i, k)) {
              dqw_dsc(i) = qw(i, k + 2) - qw(i, k);
              if (dqw_dsc(i) < zero) dqw_dsc(i) = dqw_dsc(i) - fmax2(one_half * dqw_dsc(i), qw_lapse * dz_disc);
            } else if (qw(i, k + 2) > qw(i, k + 1) && qw(i, k + 1) > qw(i, k)) {
              dqw_dsc(i) = qw(i, k + 2) - qw(i, k);
            }
          }
        }
      }
    }

  // l_use_sml_dsc_fixes: also check for cloud at ntml+1 (and ntdsc+1)
  const int p1 = l_use_sml_dsc_fixes ? 1 : 0;

  for (int i = 1; i <= n; ++i) {
    grad_t_adj(i) = zero;
    grad_q_adj(i) = zero;
    if (unstable(i)) {
      if (flux_grad == Locketal2000) {
        grad_t_adj(i) = fmin2(max_t_grad, a_grad_adj * t1_sd(i) / zh_prev(i));
        grad_q_adj(i) = zero;
      } else {
        throw std::runtime_error("kmkhz_9c: flux_grad option not ported");
      }
    }
  }

  for (int k = 1; k <= bl_levels; ++k) {
    for (int i = 1; i <= n; ++i) {
      if (k <= ntml_prev(i)) dsldz(i) = -grcp + grad_t_adj(i);
      else dsldz(i) = -grcp;
    }
    for (int i = 1; i <= n; ++i) {
      const double virt_factor = one + c_virtual * q(i, k) - qcl(i, k) - qcf(i, k);
      dqcldz(i, k) = -(dsldz(i) * dqsdt(i, k) + g * qs(i, k) / (r * t(i, k) * virt_factor)) / (one + lcrcp * dqsdt(i, k));
      dqcfdz(i, k) = -(dsldz(i) * dqsdt(i, k) + g * qs(i, k) / (r * t(i, k) * virt_factor)) * fgf / (one + lsrcp * dqsdt(i, k));
    }
    for (int i = 1; i <= n; ++i) {
      if (qcl(i, k) + qcf(i, k) > zero && cf(i, k) > 1.0e-3) {
        cfl(i, k) = cf(i, k) * qcl(i, k) / (qcl(i, k) + qcf(i, k));
        cff(i, k) = cf(i, k) * qcf(i, k) / (qcl(i, k) + qcf(i, k));
      } else {
        cfl(i, k) = zero;
        cff(i, k) = zero;
      }
    }
  }
  const bool l_check_ntp1 = l_use_sml_dsc_fixes;
  double z_cbase = uninit_value<double>(), zdsc_cbase = uninit_value<double>();
  for (int i = 1; i <= n; ++i) {
    cloud_base(i) = 0;
    zc(i) = zero;
    k_cbase(i) = 0;
    z_cf_base(i) = zh(i);
    z_ctop(i) = zh(i);
    if (coupled(i) || cumulus(i) || ntml(i) == 1) {
      cf_sml(i) = zero;
    } else {
      const int k = ntml(i);
      cf_sml(i) = fmax2(cf(i, k), cf(i, k - 1));
      if (l_check_ntp1) cf_sml(i) = fmax2(cf_sml(i), cf(i, k + 1));
    }
  }
  for (int i = 1; i <= n; ++i) {
    k_level(i) = ntml(i);
    if (cf_sml(i) > sc_cftol) {
      if (!l_check_ntp1) k_level(i) = ntml(i) - 1;
      while (cf(i, k_level(i) > 1 ? k_level(i) : 1) > sc_cftol && k_level(i) >= 2) k_level(i) = k_level(i) - 1;
    }
  }
  for (int i = 1; i <= n; ++i) {
    if (cf_sml(i) > sc_cftol) {
      if (k_level(i) == 1 && cf(i, k_level(i) > 1 ? k_level(i) : 1) > sc_cftol) z_cf_base(i) = zero;
      else z_cf_base(i) = z_uv(i, k_level(i) + 1);
      zc(i) = z_ctop(i) - z_cf_base(i);
    }
  }
  for (int i = 1; i <= n; ++i) {
    for (int k = (bl_levels < ntml(i) + p1 ? bl_levels : ntml(i) + p1); k >= 1; --k) {
      if (!cloud_base(i) && cf_sml(i) > sc_cftol) {
        if (k == 1) cloud_base(i) = 1;
        else if (cf(i, k - 1) < cf(i, k)) cloud_base(i) = 1;
        k_cbase(i) = k;
      }
    }
  }
  for (int i = 1; i <= n; ++i) {
    if (cloud_base(i) && k_cbase(i) != 0) {
      const int kc = k_cbase(i);
      z_cbase = z_tq(i, kc) - qcl(i, kc) / (cf(i, kc) * dqcldz(i, kc));
      if (dqcfdz(i, kc) > zero) {
        z_cbase = fmin2(z_cbase, z_tq(i, kc) - qcf(i, kc) / (cf(i, kc) * dqcfdz(i, kc)));
      } else {
        int k_cff = kc;
        if (k_cff > 1) {
          while (cff(i, k_cff) > sc_cftol && k_cff > 1) k_cff = k_cff - 1;
        }
        if (cff(i, k_cff) <= sc_cftol && k_cff < kc) k_cff = k_cff + 1;
        z_cbase = fmin2(z_cbase, z_top(i, k_cff) - dzl(i, k_cff) * cff(i, k_cff) / cf(i, k_cff));
      }
      z_cbase = fmin2(z_uv(i, ntml(i) + 1), fmax2(z_cf_base(i), z_cbase));
      zc(i) = z_ctop(i) - z_cbase;
    }
  }

  for (int i = 1; i <= n; ++i) {
    cloud_base(i) = 0;
    zc_dsc(i) = zero;
    k_cbase(i) = 0;
    z_cf_base(i) = zhsc(i);
    z_ctop(i) = zhsc(i);
    if (dsc(i)) {
      const int k = ntdsc(i);
      cf_dsc(i) = fmax2(cf(i, k), cf(i, k - 1));
      if (l_check_ntp1) cf_dsc(i) = fmax2(cf_dsc(i), cf(i, k + 1));
    } else {
      cf_dsc(i) = zero;
    }
  }
  for (int i = 1; i <= n; ++i) {
    k_level(i) = ntdsc(i);
    if (cf_dsc(i) > sc_cftol) {
      if (!l_check_ntp1) k_level(i) = 2 > ntdsc(i) - 1 ? 2 : ntdsc(i) - 1;
      while (cf(i, k_level(i)) > sc_cftol && k_level(i) >= 2) k_level(i) = k_level(i) - 1;
    }
  }
  for (int i = 1; i <= n; ++i) {
    if (cf_dsc(i) > sc_cftol) {
      if (k_level(i) == 1 && cf(i, k_level(i) > 1 ? k_level(i) : 1) > sc_cftol) z_cf_base(i) = zero;
      else z_cf_base(i) = z_uv(i, k_level(i) + 1);
      zc_dsc(i) = z_ctop(i) - z_cf_base(i);
    }
  }
  for (int i = 1; i <= n; ++i) {
    for (int k = (bl_levels < ntdsc(i) + p1 ? bl_levels : ntdsc(i) + p1); k >= 1; --k) {
      if (!cloud_base(i) && cf_dsc(i) > sc_cftol) {
        if (k == 1) cloud_base(i) = 1;
        else if (cf(i, k - 1) < cf(i, k)) cloud_base(i) = 1;
        k_cbase(i) = k;
      }
    }
  }
  for (int i = 1; i <= n; ++i) {
    if (cloud_base(i) && k_cbase(i) != 0) {
      const int kc = k_cbase(i);
      z_cbase = z_tq(i, kc) - qcl(i, kc) / (cf(i, kc) * dqcldz(i, kc));
      if (dqcfdz(i, kc) > zero) {
        z_cbase = fmin2(z_cbase, z_tq(i, kc) - qcf(i, kc) / (cf(i, kc) * dqcfdz(i, kc)));
      } else {
        int k_cff = kc;
        if (k_cff > 1) {
          while (cff(i, k_cff) > sc_cftol && k_cff > 1) k_cff = k_cff - 1;
        }
        if (cff(i, k_cff) <= sc_cftol && k_cff < kc) k_cff = k_cff + 1;
        z_cbase = fmin2(z_cbase, z_top(i, k_cff) - dzl(i, k_cff) * cff(i, k_cff) / cf(i, k_cff));
      }
      z_cbase = fmin2(z_uv(i, ntdsc(i) + 1), fmax2(z_cf_base(i), z_cbase));
      zc_dsc(i) = z_ctop(i) - z_cbase;
    }
    zc_dsc(i) = fmin2(zc_dsc(i), dscdepth(i));
  }

  for (int k = 2; k <= bl_levels; ++k) {
    for (int i = 1; i <= n; ++i) {
      if (k <= ntml_prev(i) || l_converge_ga) {
        grad_t_adj_inv_rdz(i) = grad_t_adj(i) / rdz(i, k);
        grad_q_adj_inv_rdz(i) = grad_q_adj(i) / rdz(i, k);
      } else {
        grad_t_adj_inv_rdz(i) = zero;
        grad_q_adj_inv_rdz(i) = zero;
      }
      cf_for_wb(i) = zero;
      z_cbase = zh(i) - zc(i);
      zdsc_cbase = zhsc(i) - zc_dsc(i);
      if (z_tq(i, k) <= zh(i) && z_tq(i, k) >= z_cbase) cf_for_wb(i) = cf_sml(i);
      if (z_tq(i, k) <= zhsc(i) && z_tq(i, k) >= zdsc_cbase) cf_for_wb(i) = cf_dsc(i);
    }
    for (int i = 1; i <= n; ++i) {
      const double dqw = qw(i, k) - qw(i, k - 1);
      const double dsl = sl(i, k) - sl(i, k - 1);
      const double dsl_ga = dsl - grad_t_adj_inv_rdz(i);
      const double dqw_ga = dqw - grad_q_adj_inv_rdz(i);
      db_ga_dry(i, k) = -g * (btm(i, k - 1) * dsl_ga + bqm(i, k - 1) * dqw_ga);
      db_noga_dry(i, k) = -g * (btm(i, k - 1) * dsl + bqm(i, k - 1) * dqw);
      db_ga_cld(i, k) = -g * (btm_cld(i, k - 1) * dsl_ga + bqm_cld(i, k - 1) * dqw_ga);
      db_noga_cld(i, k) = -g * (btm_cld(i, k - 1) * dsl + bqm_cld(i, k - 1) * dqw);
      db_ga_cld(i, k) = db_ga_dry(i, k) * (one - cf_for_wb(i)) + db_ga_cld(i, k) * cf_for_wb(i);
      db_noga_cld(i, k) = db_noga_dry(i, k) * (one - cf_for_wb(i)) + db_noga_cld(i, k) * cf_for_wb(i);
    }
  }

  for (int i = 1; i <= n; ++i) {
    zeta_r_dsc(i) = zero;
    chi_s_dsct(i) = zero;
    d_siems_dsc(i) = zero;
    br_fback_dsc(i) = zero;
    cld_factor_dsc(i) = zero;
    bt_dsct(i) = zero;
    btt_dsct(i) = zero;
    db_dsct(i) = zero;
    db_dsct_cld(i) = zero;
    chi_s_top(i) = zero;
    d_siems(i) = zero;
    br_fback(i) = zero;
    cld_factor(i) = zero;
    bt_top(i) = zero;
    btt_top(i) = zero;
    btc_top(i) = zero;
    db_top(i) = zero;
    db_top_cld(i) = zero;
    z_cld(i) = zero;
    z_cld_dsc(i) = zero;
  }
  for (int i = 1; i <= n; ++i) {
    bflux_surf(i) = one_half * g * ((btm(i, 1) + btm(i, ntml(i))) * ftl(i, 1) + (bqm(i, 1) + bqm(i, ntml(i))) * fqw(i, 1));
    if (bflux_surf(i) > zero) {
      bflux_surf_sat(i) = one_half * g * ((btm_cld(i, 1) + btm_cld(i, ntml(i))) * ftl(i, 1) + (bqm_cld(i, 1) + bqm_cld(i, ntml(i))) * fqw(i, 1));
      if (coupled(i))
        bflux_surf_sat(i) = one_half * g * ((btm_cld(i, 1) + btm_cld(i, ntdsc(i))) * ftl(i, 1) + (bqm_cld(i, 1) + bqm_cld(i, ntdsc(i))) * fqw(i, 1));
    } else {
      bflux_surf_sat(i) = zero;
    }
  }

  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int k = 1; k <= bl_levels; ++k)
      for (int i = ii; i <= seg_end(ii); ++i) {
        if (k <= ntml(i) + 1) {
          z_cld(i) = z_cld(i) + cf(i, k) * one_half * dzl(i, k) + fmin2(cfl(i, k) * one_half * dzl(i, k), qcl(i, k) / dqcldz(i, k));
          if (dqcfdz(i, k) > zero) z_cld(i) = z_cld(i) + fmin2(cff(i, k) * one_half * dzl(i, k), qcf(i, k) / dqcfdz(i, k));
          else z_cld(i) = z_cld(i) + cff(i, k) * one_half * dzl(i, k);
        }
        if (dsc(i) && k <= ntdsc(i) + 1 && (coupled(i) || z_top(i, k) >= zhsc(i) - zc_dsc(i))) {
          z_cld_dsc(i) = z_cld_dsc(i) + cf(i, k) * one_half * dzl(i, k) + fmin2(cfl(i, k) * one_half * dzl(i, k), qcl(i, k) / dqcldz(i, k));
          if (dqcfdz(i, k) > zero) z_cld_dsc(i) = z_cld_dsc(i) + fmin2(cff(i, k) * one_half * dzl(i, k), qcf(i, k) / dqcfdz(i, k));
          else z_cld_dsc(i) = z_cld_dsc(i) + cff(i, k) * one_half * dzl(i, k);
        }
      }

  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int i = ii; i <= seg_end(ii); ++i) {
      qcl_ic_top(i) = zero;
      qcf_ic_top(i) = zero;
      double cfl_ml = zero, cff_ml = zero;
      double dqw = uninit_value<double>(), dsl = uninit_value<double>(), dqcl, dqcf, db_disc;
      int kp, kmax;
      const int km = ntml(i);
      if (sml_disc_inv(i) == 1) {
        if (cf_sml(i) > zero) {
          kmax = km;
          if (cf(i, km - 1) > cf(i, km)) kmax = km - 1;
          if (l_check_ntp1 && cf(i, km + 1) > cf(i, kmax)) kmax = km + 1;
          cfl_ml = cf_sml(i) * cfl(i, kmax) / (cfl(i, kmax) + cff(i, kmax) + rbl_eps);
          cff_ml = cf_sml(i) * cff(i, kmax) / (cfl(i, kmax) + cff(i, kmax) + rbl_eps);
          if (cfl_ml > 0.01) qcl_ic_top(i) = qcl(i, kmax) / cfl_ml + (zh(i) - z_tq(i, km)) * dqcldz(i, km);
          if (cff_ml > 0.01) qcf_ic_top(i) = qcf(i, kmax) / cff_ml + (zh(i) - z_tq(i, km)) * dqcfdz(i, km);
        }
        dqw = dqw_sml(i);
        dsl = dsl_sml(i);
        dqcl = -cfl_ml * qcl_ic_top(i);
        dqcf = -cff_ml * qcf_ic_top(i);
        db_disc = g * (btm(i, km) * dsl + bqm(i, km) * dqw + (lcrcp * btm(i, km) - etar * bqm(i, km)) * dqcl +
                       (lsrcp * btm(i, km) - etar * bqm(i, km)) * dqcf);
        if (db_disc > 0.03) {
          db_top(i) = db_disc;
        } else {
          sml_disc_inv(i) = 0;
          zh(i) = z_uv(i, ntml(i) + 1);
        }
      }
      if (sml_disc_inv(i) == 0) {
        kp = km + 1;
        dqw = qw(i, kp) - qw(i, km);
        dsl = sl(i, kp) - sl(i, km);
        qcl_ic_top(i) = qcl(i, km);
        qcf_ic_top(i) = qcf(i, km);
        dqcl = qcl(i, kp) - qcl_ic_top(i);
        dqcf = qcf(i, kp) - qcf_ic_top(i);
        db_top(i) = g * (btm(i, km) * dsl + bqm(i, km) * dqw + (lcrcp * btm(i, km) - etar * bqm(i, km)) * dqcl +
                         (lsrcp * btm(i, km) - etar * bqm(i, km)) * dqcf);
      }
      db_top_cld(i) = g * (btm_cld(i, km) * dsl + bqm_cld(i, km) * dqw);
      const double denom = a_qsm(i, km) * dqw - a_dqsdtm(i, km) * dsl;
      if (std::fabs(denom) > rbl_eps) {
        chi_s_top(i) = -qcl_ic_top(i) / denom;
        chi_s_top(i) = fmax2(zero, fmin2(chi_s_top(i), one));
      }
      if (db_top(i) < 0.003) {
        db_top(i) = 0.003;
        db_top_cld(i) = zero;
        chi_s_top(i) = zero;
      }
    }

  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int i = ii; i <= seg_end(ii); ++i) {
      if (dsc(i)) {
        qcl_ic_top(i) = zero;
        qcf_ic_top(i) = zero;
        double cfl_ml = zero, cff_ml = zero;
        double dqw = uninit_value<double>(), dsl = uninit_value<double>(), dqcl, dqcf, db_disc;
        int kp, kmax;
        const int km = ntdsc(i);
        if (dsc_disc_inv(i) == 1) {
          if (cf_dsc(i) > zero) {
            kmax = km;
            if (cf(i, km - 1) > cf(i, km)) kmax = km - 1;
            if (l_check_ntp1 && cf(i, km + 1) > cf(i, kmax)) kmax = km + 1;
            cfl_ml = cf_dsc(i) * cfl(i, kmax) / (cfl(i, kmax) + cff(i, kmax) + rbl_eps);
            cff_ml = cf_dsc(i) * cff(i, kmax) / (cfl(i, kmax) + cff(i, kmax) + rbl_eps);
            if (cfl_ml > 0.01) qcl_ic_top(i) = qcl(i, kmax) / cfl_ml + (zhsc(i) - z_tq(i, km)) * dqcldz(i, km);
            if (cff_ml > 0.01) qcf_ic_top(i) = qcf(i, kmax) / cff_ml + (zhsc(i) - z_tq(i, km)) * dqcfdz(i, km);
          }
          dqw = dqw_dsc(i);
          dsl = dsl_dsc(i);
          dqcl = -cfl_ml * qcl_ic_top(i);
          dqcf = -cff_ml * qcf_ic_top(i);
          db_disc = g * (btm(i, km) * dsl + bqm(i, km) * dqw + (lcrcp * btm(i, km) - etar * bqm(i, km)) * dqcl +
                         (lsrcp * btm(i, km) - etar * bqm(i, km)) * dqcf);
          if (db_disc > 0.03) {
            db_dsct(i) = db_disc;
          } else {
            dsc_disc_inv(i) = 0;
            zhsc(i) = z_uv(i, ntdsc(i) + 1);
          }
        }
        if (dsc_disc_inv(i) == 0) {
          kp = km + 1;
          dqw = qw(i, kp) - qw(i, km);
          dsl = sl(i, kp) - sl(i, km);
          qcl_ic_top(i) = qcl(i, km);
          qcf_ic_top(i) = qcf(i, km);
          dqcl = qcl(i, kp) - qcl_ic_top(i);
          dqcf = qcf(i, kp) - qcf_ic_top(i);
          db_dsct(i) = g * (btm(i, km) * dsl + bqm(i, km) * dqw + (lcrcp * btm(i, km) - etar * bqm(i, km)) * dqcl +
                            (lsrcp * btm(i, km) - etar * bqm(i, km)) * dqcf);
        }
        db_dsct_cld(i) = g * (btm_cld(i, km) * dsl + bqm_cld(i, km) * dqw);
        const double denom = a_qsm(i, km) * dqw - a_dqsdtm(i, km) * dsl;
        if (std::fabs(denom) > rbl_eps) {
          chi_s_dsct(i) = -qcl_ic_top(i) / denom;
          chi_s_dsct(i) = fmax2(zero, fmin2(chi_s_dsct(i), one));
        }
        if (db_dsct(i) < 0.003) {
          db_dsct(i) = 0.003;
          db_dsct_cld(i) = zero;
          chi_s_dsct(i) = zero;
        }
      }
      {
        int k = ntml(i);
        int kp2 = k + 1 + sml_disc_inv(i) < bl_levels ? k + 1 + sml_disc_inv(i) : bl_levels;
        cld_factor(i) = fmax2(zero, cf_sml(i) - cf(i, kp2));
        bt_top(i) = g * btm(i, k);
        btt_top(i) = g * btm_cld(i, k);
        btc_top(i) = btt_top(i);
        if (dsc(i)) {
          k = ntdsc(i);
          kp2 = k + 1 + dsc_disc_inv(i) < bl_levels ? k + 1 + dsc_disc_inv(i) : bl_levels;
          cld_factor_dsc(i) = fmax2(zero, cf_dsc(i) - cf(i, kp2));
          bt_dsct(i) = g * btm(i, k);
          btt_dsct(i) = g * btm_cld(i, k);
        }
      }
    }
  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int i = ii; i <= seg_end(ii); ++i) {
      z_cld(i) = fmin2(z_cld(i), zh(i));
      z_cld_dsc(i) = fmin2(z_cld_dsc(i), zhsc(i));
      if (coupled(i)) {
        zeta_s(i) = one - z_cld_dsc(i) / zhsc(i);
        zeta_r(i) = one - zc_dsc(i) / zhsc(i);
      } else {
        zeta_s(i) = one - z_cld(i) / zh(i);
        zeta_r(i) = one - zc(i) / zh(i);
      }
      if (db_top_cld(i) >= zero) {
        db_top_cld(i) = zero;
        d_siems(i) = zero;
        br_fback(i) = zero;
      } else {
        db_top_cld(i) = -db_top_cld(i) * cld_factor(i);
        d_siems(i) = fmax2(zero, chi_s_top(i) * db_top_cld(i) / (db_top(i) + rbl_eps));
        br_fback(i) = fmin2(one, 10.0 * d_siems(i));
        zeta_r(i) = zeta_r(i) + (one - zeta_r(i)) * br_fback(i);
      }
      if (dsc(i)) {
        if (coupled(i)) zeta_r_dsc(i) = one - zc_dsc(i) / zhsc(i);
        else zeta_r_dsc(i) = one - zc_dsc(i) / dscdepth(i);
        if (db_dsct_cld(i) >= zero) {
          db_dsct_cld(i) = zero;
          d_siems_dsc(i) = zero;
          br_fback_dsc(i) = zero;
        } else {
          db_dsct_cld(i) = -db_dsct_cld(i) * cld_factor_dsc(i);
          d_siems_dsc(i) = fmax2(zero, chi_s_dsct(i) * db_dsct_cld(i) / (db_dsct(i) + rbl_eps));
          br_fback_dsc(i) = fmin2(one, 10.0 * d_siems_dsc(i));
          if (entr_enhance_by_cu == Buoyrev_feedback && cumulus(i) && d_siems_dsc(i) < 0.1 && d_siems_dsc(i) > rbl_eps) {
            const double cu_depth_fac = one_half * (one + std::tanh(((zhpar(i) - zh(i)) - 700.0) / 100.0));
            br_fback_dsc(i) = cu_depth_fac + (one - cu_depth_fac) * br_fback_dsc(i);
          }
          zeta_r_dsc(i) = zeta_r_dsc(i) + (one - zeta_r_dsc(i)) * br_fback_dsc(i);
        }
      }
    }

  for (int i = 1; i <= n; ++i) {
    k_cloud_top(i) = 0;
    df_top_over_cp(i) = zero;
    df_inv_sml(i) = zero;
  }
  // l_new_kcloudtop
  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int i = ii; i <= seg_end(ii); ++i) {
      const int k_rad_lim = ntml(i) + 1;
      const double z_rad_lim = fmax2(z_tq(i, k_rad_lim) + 0.1, 1.2 * zh(i));
      int k = 1;
      while (z_tq(i, k) < z_rad_lim && k < bl_levels) {
        if (dflw_over_cp(i, k) > df_top_over_cp(i) && z_tq(i, k) > one_half * zh(i)) {
          k_cloud_top(i) = k;
          df_top_over_cp(i) = dflw_over_cp(i, k);
        }
        k = k + 1;
      }
      k = k_cloud_top(i);
      if (k > 1 && k < bl_levels - 1) {
        if (dflw_over_cp(i, k + 1) < 1.5 * dflw_over_cp(i, k + 2)) k_cloud_top(i) = k - 1;
      }
    }
  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int i = ii; i <= seg_end(ii); ++i) {
      k_level(i) = k_cloud_top(i);
      if (k_cloud_top(i) > 1) {
        const int k_rad_lim = 1;
        int k = k_cloud_top(i) - 1;
        int kl = k > 1 ? k : 1;
        while (k > k_rad_lim && dflw_over_cp(i, kl) > zero && z_tq(i, kl) > one_half * zh(i)) {
          k_level(i) = k;
          k = k - 1;
          kl = k > 1 ? k : 1;
        }
      }
    }
  for (int ii = 1; ii <= n; ii += bl_seg)
    for (int i = ii; i <= seg_end(ii); ++i) {
      if (k_cloud_top(i) > 0) {
        double dflw_inv = zero, dfsw_inv = zero;
        if (k_cloud_top(i) < bl_levels) {
          const int k = k_cloud_top(i) + 1;
          if (k < bl_levels) {
            dflw_inv = dflw_over_cp(i, k) - dflw_over_cp(i, k + 1) * dzl(i, k) / dzl(i, k + 1);
            dfsw_inv = dfsw_over_cp(i, k) - dfsw_over_cp(i, k + 1) * dzl(i, k) / dzl(i, k + 1);
          } else {
            dflw_inv = dflw_over_cp(i, k);
            dfsw_inv = dfsw_over_cp(i, k);
          }
          dflw_inv = fmax2(dflw_inv, zero);
          dfsw_inv = fmin2(dfsw_inv, zero);
        }
        df_inv_sml(i) = dflw_inv + dfsw_inv;
        df_top_over_cp(i) = frad_lw(i, k_cloud_top(i) + 1) - frad_lw(i, k_level(i)) + dflw_inv;
        const double dfsw_top = frad_sw(i, k_cloud_top(i) + 1) - frad_sw(i, k_level(i)) + dfsw_inv;
        df_top_over_cp(i) = fmax2(zero, df_top_over_cp(i) + dfsw_frac * dfsw_top);
      }
    }

  for (int i = 1; i <= n; ++i) {
    if (k_cloud_top(i) == 0) k_cloud_top(i) = ntml(i);
    ft_nt_zh(i) = frad(i, k_cloud_top(i) + 1) + df_inv_sml(i);
    ft_nt_zh(i) = ft_nt_zh(i) + FMIC(i, ntml(i) + 2, 1) + FSUBS(i, ntml(i), 1);
    fq_nt_zh(i) = FMIC(i, ntml(i) + 2, 2) + FSUBS(i, ntml(i), 2);
    ft_nt_zhsc(i) = zero;
    ft_nt_zhsc(i) = zero;
    fq_nt_zhsc(i) = zero;
    if (dsc(i)) {
      if (k_cloud_dsct(i) == 0) k_cloud_dsct(i) = ntdsc(i);
      ft_nt_zhsc(i) = frad(i, k_cloud_dsct(i) + 1) + df_inv_dsc(i);
      ft_nt_zhsc(i) = ft_nt_zhsc(i) + FMIC(i, ntdsc(i) + 2, 1) + FSUBS(i, ntdsc(i), 1);
      fq_nt_zhsc(i) = FMIC(i, ntdsc(i) + 2, 2) + FSUBS(i, ntdsc(i), 2);
    }
  }

  for (int i = 1; i <= n; ++i) {
    ntml_save(i) = ntml(i);
    dsc_save(i) = dsc(i);
    dsc_removed(i) = 0;
  }

  excf_nl_9c(n, bl_levels, BL_diag, rdz, z_uv, z_tq, rho_mix, rho_wet_tq, rhostar_gb, v_s, fb_surf, zhpar, zh_prev,
             z_lcl, btm, bqm, btm_cld, bqm_cld, cf_sml, cf_dsc, bflux_surf, bflux_surf_sat, zeta_s, svl_diff_frac,
             df_top_over_cp, zeta_r, bt_top, btt_top, btc_top, db_top, db_top_cld, chi_s_top, br_fback,
             df_dsct_over_cp, zeta_r_dsc, bt_dsct, btt_dsct, db_dsct, db_dsct_cld, chi_s_dsct, br_fback_dsc, db_ga_dry,
             db_noga_dry, db_ga_cld, db_noga_cld, dsl_sml, dqw_sml, dsl_dsc, dqw_dsc, ft_nt, fq_nt, sl, qw, dsc_removed,
             dsc, cumulus, coupled, ntml, zh, zhsc, dscdepth, ntdsc, zc, zc_dsc, ft_nt_zh, ft_nt_zhsc, fq_nt_zh,
             fq_nt_zhsc, dzh, rhokm, rhokh, rhokm_top, rhokh_top, rhokh_top_ent, rhokh_dsct_ent, rhokh_surf_ent,
             rhof2, rhofsc, f_ngstress, tke_nl, zdsc_base, nbdsc);

  for (int i = 1; i <= n; ++i) {
    if (dsc(i) && !dsc_save(i)) {
      dsl_dsc(i) = dsl_sml(i);
      dqw_dsc(i) = dqw_sml(i);
      db_dsct(i) = db_top(i);
      zc_dsc(i) = zc(i);
      dsc_disc_inv(i) = sml_disc_inv(i);
      sml_disc_inv(i) = 0;
      dsl_sml(i) = zero;
      dqw_sml(i) = zero;
      df_inv_dsc(i) = df_inv_sml(i);
      df_inv_sml(i) = zero;
      res_inv(i) = 0;
      dzh(i) = rmdi;
    }
  }
  if (l_use_sml_dsc_fixes) {
    for (int i = 1; i <= n; ++i) {
      if (dsc_removed(i) == 1) {
        // decoupled layer removed in EXCF_NL because it had no turbulence forcing
        dsl_dsc(i) = zero;
        dqw_dsc(i) = zero;
        dsc_disc_inv(i) = 0;
        df_inv_dsc(i) = zero;
      } else if (dsc_removed(i) == 2) {
        // decoupled layer recoupled with surface layer
        dsl_sml(i) = dsl_dsc(i);
        dqw_sml(i) = dqw_dsc(i);
        dsl_dsc(i) = zero;
        dqw_dsc(i) = zero;
        sml_disc_inv(i) = dsc_disc_inv(i);
        dsc_disc_inv(i) = 0;
        df_inv_sml(i) = df_inv_dsc(i);
        df_inv_dsc(i) = zero;
        res_inv(i) = 0;
        dzh(i) = rmdi;
      }
    }
  } else
  for (int i = 1; i <= n; ++i) {
    if (!dsc(i) && dsc_save(i)) {
      if (ntml_save(i) == ntml(i)) {
        dsl_dsc(i) = zero;
        dqw_dsc(i) = zero;
        dsc_disc_inv(i) = 0;
        df_inv_dsc(i) = zero;
      } else {
        dsl_sml(i) = dsl_dsc(i);
        dqw_sml(i) = dqw_dsc(i);
        dsl_dsc(i) = zero;
        dqw_dsc(i) = zero;
        sml_disc_inv(i) = dsc_disc_inv(i);
        dsc_disc_inv(i) = 0;
        df_inv_sml(i) = df_inv_dsc(i);
        df_inv_dsc(i) = zero;
        res_inv(i) = 0;
        dzh(i) = rmdi;
      }
    }
  }

  // 11. "explicit" entrainment fluxes of SL and QW
  for (int i = 1; i <= n; ++i) {
    ft_nt_dscb(i) = ft_nt(i, 1);
    if (nbdsc(i) > 1) {
      const int k = nbdsc(i);
      ft_nt_dscb(i) = ft_nt(i, k - 1) + (ft_nt(i, k) - ft_nt(i, k - 1)) * (zdsc_base(i) - z_uv(i, k - 1)) / dzl(i, k - 1);
    }
  }

  for (int i = 1; i <= n; ++i) {
    zh_np1(i) = zero;
    t_frac(i) = zero;
    zrzi(i) = zero;
    we_rho(i) = zero;
    tothf_zh(i) = zero;
    totqf_zh(i) = zero;
    int k = ntml(i) + 1;
    we_parm(i) = rdz(i, k) * (rhokh_top_ent(i) + rhokh_surf_ent(i)) / rho_mix(i, k);
    if (sml_disc_inv(i) == 1 && !coupled(i) && (rhokh_top_ent(i) + rhokh_surf_ent(i)) > zero) {
      if (zh(i) >= z_tq(i, k)) w_ls(i) = w(i, k) + (w(i, k + 1) - w(i, k)) * (zh(i) - z_tq(i, k)) * rdz(i, k + 1);
      else w_ls(i) = w(i, k) + (w(i, k) - w(i, k - 1)) * (zh(i) - z_tq(i, k)) * rdz(i, k);
      w_ls(i) = fmin2(w_ls(i), zero);
      zh_np1(i) = zh(i) + timestep * (we_parm(i) + w_ls(i));
      zh_np1(i) = fmax2(zh_np1(i), z_uv(i, k - 1));
      if (zh_np1(i) > z_top(i, k + 1)) {
        zh_np1(i) = z_top(i, k + 1);
        we_parm(i) = (z_top(i, k + 1) - zh(i)) / timestep - w_ls(i);
      }
      if (zh_np1(i) > z_uv(i, ntml(i) + 2)) {
        ntml(i) = ntml(i) + 1;
        k = ntml(i) + 1;
        sml_disc_inv(i) = 2;
        t_frac(i) = (zh_np1(i) - z_uv(i, k)) / (zh_np1(i) - zh(i));
        zh_frac(i) = one_half * t_frac(i) * (zh_np1(i) - z_uv(i, k)) / dzl(i, k);
      } else if (zh_np1(i) >= z_uv(i, ntml(i) + 1)) {
        t_frac(i) = one;
        zh_frac(i) = (one_half * (zh(i) + zh_np1(i)) - z_uv(i, k)) / dzl(i, k);
      } else {
        if (ntml(i) >= 2) {
          ntml(i) = ntml(i) - 1;
          k = ntml(i) + 1;
          rhokh_top(i, k + 1) = zero;
          rhokh(i, k + 1) = zero;
        }
        t_frac(i) = zero;
        zh_frac(i) = zero;
        sml_disc_inv(i) = 0;
      }
      we_rho(i) = rho_mix(i, k) * we_parm(i);
      zrzi(i) = z_uv(i, k) * 2.0 / (zh(i) + zh_np1(i));
    }
  }

  double c_ws;
  if (flux_grad == LockWhelan2006) c_ws = 0.42;
  else if (flux_grad == HoltBov1993) c_ws = 0.6;
  else c_ws = 0.25;
  const double c_tke = 1.33 / (vkman * frpow(c_ws, two_thirds));

  for (int i = 1; i <= n; ++i) {
    int k = ntml(i) + 1;
    if (t_frac(i) > zero) {
      rhokh_top(i, k) = zero;
      rhokh(i, k) = zero;
      tothf_zh(i) = -we_rho(i) * dsl_sml(i) + ft_nt_zh(i);
      double tothf_efl = ft_nt(i, 1) + ftl(i, 1) + (tothf_zh(i) - ft_nt(i, 1) - ftl(i, 1)) * zrzi(i);
      const double ml_tend = -(tothf_zh(i) - ft_nt(i, 1) - ftl(i, 1)) / zh(i);
      double fa_tend = zero;
      if (k + 1 <= bl_levels) fa_tend = -(ft_nt(i, k + 2) - ft_nt(i, k + 1)) / dzl(i, k + 1);
      double inv_tend = zh_frac(i) * ml_tend + (one - zh_frac(i)) * fa_tend;
      if (we_parm(i) + w_ls(i) >= zero) {
        tothf_efl = fmin2(tothf_efl, ft_nt(i, k + 1) + inv_tend * dzl(i, k));
        inv_tend = (sl(i, k - 1) - sl(i, k)) / timestep + (ft_nt(i, 1) + ftl(i, 1)) / z_uv(i, k);
        tothf_efl = fmax2(tothf_efl, (ft_nt(i, k + 1) + inv_tend * dzl(i, k)) / (one + dzl(i, k) / z_uv(i, k)));
      } else {
        tothf_efl = fmax2(tothf_efl, ft_nt(i, k + 1) + inv_tend * dzl(i, k));
      }
      ftl(i, k) = t_frac(i) * (tothf_efl - ft_nt(i, k));
    } else {
      rhokh_top(i, k) = fmax2(rhokh_top(i, k), rhokh_top_ent(i));
      rhokh(i, k) = fmax2(rhokh(i, k), rhokh_surf_ent(i));
      if (res_inv(i) == 1) {
        const double prandtl_l = fmin2(rhokm(i, k) / (rbl_eps + rhokh_surf_ent(i)), pr_max);
        double w_m = uninit_value<double>();
        if (BL_diag.l_tke) w_m = frpow(v_s(i) * v_s(i) * v_s(i) + c_ws * zh(i) * fb_surf(i), one_third);
        if (bl_res_inv == cosine_inv_flux) {
          const double svl_lapse_rho = (svl(i, k) - svl(i, k - 1)) / ((z_tq(i, k) - z_tq(i, k - 1)) * rho_mix(i, k));
          int kl = k + 1;
          while (z_uv(i, kl) < zh(i) + dzh(i) && kl <= bl_levels) {
            const double recip_svl_lapse = (z_tq(i, kl) - z_tq(i, kl - 1)) / fmax2(0.01, svl(i, kl) - svl(i, kl - 1));
            double rhok_inv = rhokh_surf_ent(i) * svl_lapse_rho * rho_mix(i, kl) * recip_svl_lapse *
                              std::cos(one_half * pi * (z_uv(i, kl) - zh(i)) / dzh(i));
            rhok_inv = fmin2(rhok_inv, 1000.0);
            rhokh(i, kl) = fmax2(rhokh(i, kl), rhok_inv);
            rhok_inv = prandtl_l * rhok_inv * rdz(i, kl) * (z_uv(i, kl) - z_uv(i, kl - 1)) * rho_wet_tq(i, kl - 1) / rho_mix(i, kl);
            rhokm(i, kl) = fmax2(rhokm(i, kl), rhok_inv);
            if (BL_diag.l_tke) tke_nl(i, kl) = fmax2(tke_nl(i, kl), rhok_inv * c_tke * w_m / zh(i));
            kl = kl + 1;
          }
        } else {
          throw std::runtime_error("kmkhz_9c: bl_res_inv option not ported");
        }
      }
    }
  }

  for (int i = 1; i <= n; ++i) {
    zhsc_np1(i) = zero;
    t_frac_dsc(i) = zero;
    zrzi_dsc(i) = zero;
    we_rho_dsc(i) = zero;
    tothf_zhsc(i) = zero;
    totqf_zhsc(i) = zero;
    int k = ntdsc(i) + 1;
    we_dsc_parm(i) = rdz(i, k) * rhokh_dsct_ent(i) / rho_mix(i, k);
    if (dsc_disc_inv(i) == 1 && rhokh_dsct_ent(i) > zero) {
      if (zhsc(i) >= z_tq(i, k)) w_ls_dsc(i) = w(i, k) + (w(i, k + 1) - w(i, k)) * (zhsc(i) - z_tq(i, k)) * rdz(i, k + 1);
      else w_ls_dsc(i) = w(i, k) + (w(i, k) - w(i, k - 1)) * (zhsc(i) - z_tq(i, k)) * rdz(i, k);
      w_ls_dsc(i) = fmin2(w_ls_dsc(i), zero);
      zhsc_np1(i) = zhsc(i) + timestep * (we_dsc_parm(i) + w_ls_dsc(i));
      zhsc_np1(i) = fmax2(zhsc_np1(i), z_uv(i, k - 1));
      if (zhsc_np1(i) > z_top(i, k + 1)) {
        zhsc_np1(i) = z_top(i, k + 1);
        we_dsc_parm(i) = (z_top(i, k + 1) - zhsc(i)) / timestep - w_ls_dsc(i);
      }
      if (zhsc_np1(i) > z_uv(i, ntdsc(i) + 2)) {
        ntdsc(i) = ntdsc(i) + 1;
        k = ntdsc(i) + 1;
        dsc_disc_inv(i) = 2;
        t_frac_dsc(i) = (zhsc_np1(i) - z_uv(i, k)) / (zhsc_np1(i) - zhsc(i));
        zhsc_frac(i) = one_half * t_frac_dsc(i) * (zhsc_np1(i) - z_uv(i, k)) / dzl(i, k);
      } else if (zhsc_np1(i) > z_uv(i, ntdsc(i) + 1)) {
        t_frac_dsc(i) = one;
        zhsc_frac(i) = (one_half * (zhsc(i) + zhsc_np1(i)) - z_uv(i, k)) / dzl(i, k);
      } else {
        ntdsc(i) = ntdsc(i) - 1;
        k = ntdsc(i) + 1;
        rhokh_top(i, k + 1) = zero;
        rhokh(i, k + 1) = zero;
        t_frac_dsc(i) = zero;
        zhsc_frac(i) = zero;
        dsc_disc_inv(i) = 0;
      }
      we_rho_dsc(i) = rho_mix(i, k) * we_dsc_parm(i);
      zrzi_dsc(i) = (z_uv(i, k) - (zhsc(i) - dscdepth(i))) / (dscdepth(i) + one_half * (zhsc_np1(i) - zhsc(i)));
    }
  }

  for (int i = 1; i <= n; ++i) {
    const int k = ntdsc(i) + 1;
    if (t_frac_dsc(i) > zero) {
      rhokh_top(i, k) = zero;
      rhokh(i, k) = zero;
      tothf_zhsc(i) = -we_rho_dsc(i) * dsl_dsc(i) + ft_nt_zhsc(i);
      double tothf_efl = ft_nt_dscb(i) + (tothf_zhsc(i) - ft_nt_dscb(i)) * zrzi_dsc(i);
      const double ml_tend = -(tothf_zhsc(i) - ft_nt_dscb(i)) / dscdepth(i);
      double fa_tend = zero;
      if (k + 1 <= bl_levels) fa_tend = -(ft_nt(i, k + 2) - ft_nt(i, k + 1)) / dzl(i, k + 1);
      double inv_tend = zhsc_frac(i) * ml_tend + (one - zhsc_frac(i)) * fa_tend;
      if (we_dsc_parm(i) + w_ls_dsc(i) >= zero) {
        tothf_efl = fmin2(tothf_efl, ft_nt(i, k + 1) + inv_tend * dzl(i, k));
        inv_tend = (sl(i, k - 1) - sl(i, k)) / timestep + ft_nt_dscb(i) / dscdepth(i);
        tothf_efl = fmax2(tothf_efl, (ft_nt(i, k + 1) + inv_tend * dzl(i, k)) / (one + dzl(i, k) / dscdepth(i)));
      } else {
        tothf_efl = fmax2(tothf_efl, ft_nt(i, k + 1) + inv_tend * dzl(i, k));
      }
      ftl(i, k) = t_frac_dsc(i) * (tothf_efl - ft_nt(i, k));
    } else if (dsc(i)) {
      rhokh_top(i, k) = fmax2(rhokh_top(i, k), rhokh_dsct_ent(i));
    }
  }

  for (int i = 1; i <= n; ++i) {
    fq_nt_dscb(i) = fq_nt(i, 1);
    if (nbdsc(i) > 1) {
      const int k = nbdsc(i);
      fq_nt_dscb(i) = fq_nt(i, k - 1) + (fq_nt(i, k) - fq_nt(i, k - 1)) * (zdsc_base(i) - z_uv(i, k - 1)) / dzl(i, k - 1);
    }
  }

  for (int i = 1; i <= n; ++i) {
    moisten(i) = 0;
    const int k = ntml(i) + 1;
    if (t_frac(i) > zero) {
      totqf_zh(i) = -we_rho(i) * dqw_sml(i) + fq_nt_zh(i);
      double totqf_efl = fq_nt(i, 1) + fqw(i, 1) + zrzi(i) * (totqf_zh(i) - fq_nt(i, 1) - fqw(i, 1));
      const double ml_tend = -(totqf_zh(i) - fq_nt(i, 1) - fqw(i, 1)) / zh(i);
      double fa_tend = zero;
      if (k + 1 <= bl_levels) fa_tend = -(fq_nt(i, k + 2) - fq_nt(i, k + 1)) / dzl(i, k + 1);
      double inv_tend = zh_frac(i) * ml_tend + (one - zh_frac(i)) * fa_tend;
      if (we_parm(i) + w_ls(i) >= zero) moisten(i) = qw(i, k) <= qw(i, k - 1);
      else moisten(i) = qw(i, k) <= qw(i, k + 1);
      if (moisten(i)) {
        totqf_efl = fmax2(totqf_efl, fq_nt(i, k + 1) + inv_tend * dzl(i, k));
        if (we_parm(i) + w_ls(i) >= zero) {
          inv_tend = (qw(i, k - 1) - qw(i, k)) / timestep + (fq_nt(i, 1) + fqw(i, 1)) / z_uv(i, k);
          totqf_efl = fmin2(totqf_efl, (fq_nt(i, k + 1) + inv_tend * dzl(i, k)) / (one + dzl(i, k) / z_uv(i, k)));
        }
      } else {
        totqf_efl = fmin2(totqf_efl, fq_nt(i, k + 1) + inv_tend * dzl(i, k));
        if (we_parm(i) + w_ls(i) >= zero) {
          inv_tend = (qw(i, k - 1) - qw(i, k)) / timestep + (fq_nt(i, 1) + fqw(i, 1)) / z_uv(i, k);
          totqf_efl = fmax2(totqf_efl, (fq_nt(i, k + 1) + inv_tend * dzl(i, k)) / (one + dzl(i, k) / z_uv(i, k)));
        }
      }
      fqw(i, k) = t_frac(i) * (totqf_efl - fq_nt(i, k));
    }
  }

  for (int i = 1; i <= n; ++i) {
    moisten(i) = 0;
    if (t_frac_dsc(i) > zero) {
      const int k = ntdsc(i) + 1;
      totqf_zhsc(i) = -we_rho_dsc(i) * dqw_dsc(i) + fq_nt_zhsc(i);
      double totqf_efl = fq_nt_dscb(i) + (totqf_zhsc(i) - fq_nt_dscb(i)) * zrzi_dsc(i);
      const double ml_tend = -(totqf_zhsc(i) - fq_nt_dscb(i)) / dscdepth(i);
      double fa_tend = zero;
      if (k + 1 <= bl_levels) fa_tend = -(fq_nt(i, k + 2) - fq_nt(i, k + 1)) / dzl(i, k + 1);
      double inv_tend = zhsc_frac(i) * ml_tend + (one - zhsc_frac(i)) * fa_tend;
      if (we_dsc_parm(i) + w_ls_dsc(i) >= zero) moisten(i) = qw(i, k) <= qw(i, k - 1);
      else moisten(i) = qw(i, k) <= qw(i, k + 1);
      if (moisten(i)) {
        totqf_efl = fmax2(totqf_efl, fq_nt(i, k + 1) + inv_tend * dzl(i, k));
        if (we_dsc_parm(i) + w_ls_dsc(i) >= zero) {
          inv_tend = (qw(i, k - 1) - qw(i, k)) / timestep + fq_nt_dscb(i) / dscdepth(i);
          totqf_efl = fmin2(totqf_efl, (fq_nt(i, k + 1) + inv_tend * dzl(i, k)) / (one + dzl(i, k) / dscdepth(i)));
        }
      } else {
        totqf_efl = fmin2(totqf_efl, fq_nt(i, k + 1) + inv_tend * dzl(i, k));
        if (we_dsc_parm(i) + w_ls_dsc(i) >= zero) {
          inv_tend = (qw(i, k - 1) - qw(i, k)) / timestep + fq_nt_dscb(i) / dscdepth(i);
          totqf_efl = fmax2(totqf_efl, (fq_nt(i, k + 1) + inv_tend * dzl(i, k)) / (one + dzl(i, k) / dscdepth(i)));
        }
      }
      fqw(i, k) = t_frac_dsc(i) * (totqf_efl - fq_nt(i, k));
    }
  }

  // BL_diag%l_tke
  for (int i = 1; i <= n; ++i) {
    if (sml_disc_inv(i) >= 1) {
      const int k = ntml(i) + 1;
      const int kp = k + 1 < bl_levels ? k + 1 : bl_levels;
      double w_var_inv = 2.0 * (ftl(i, k) / rho_mix(i, k)) / dsl_sml(i);
      w_var_inv = w_var_inv * w_var_inv * rho_mix(i, k);
      const double weight = (z_uv(i, k) - z_tq(i, k - 1)) / (z_tq(i, k) - z_tq(i, k - 1));
      const double tke_nl_rh = (one - weight) * tke_nl(i, k) + weight * tke_nl(i, kp);
      const double delta_tke = w_var_inv - tke_nl_rh;
      if (delta_tke > zero) {
        tke_nl(i, k) = tke_nl(i, k) + delta_tke;
        tke_nl(i, kp) = tke_nl(i, kp) + delta_tke;
      }
    }
    if (dsc_disc_inv(i) >= 1) {
      const int k = ntdsc(i) + 1;
      const int kp = k + 1 < bl_levels ? k + 1 : bl_levels;
      double w_var_inv = 2.0 * (ftl(i, k) / rho_mix(i, k)) / dsl_dsc(i);
      w_var_inv = w_var_inv * w_var_inv * rho_mix(i, k);
      const double weight = (z_uv(i, k) - z_tq(i, k - 1)) / (z_tq(i, k) - z_tq(i, k - 1));
      const double tke_nl_rh = (one - weight) * tke_nl(i, k) + weight * tke_nl(i, kp);
      const double delta_tke = w_var_inv - tke_nl_rh;
      if (delta_tke > zero) {
        tke_nl(i, k) = tke_nl(i, k) + delta_tke;
        tke_nl(i, kp) = tke_nl(i, kp) + delta_tke;
      }
    }
  }

  for (int i = 1; i <= n; ++i) {
    we_lim(i, 1) = zero;
    t_frac_tr(i, 1) = zero;
    zrzi_tr(i, 1) = zero;
    we_lim_dsc(i, 1) = zero;
    t_frac_dsc_tr(i, 1) = zero;
    zrzi_dsc_tr(i, 1) = zero;
    we_lim(i, 3) = zero;
    t_frac_tr(i, 3) = zero;
    zrzi_tr(i, 3) = zero;
    we_lim_dsc(i, 3) = zero;
    t_frac_dsc_tr(i, 3) = zero;
    zrzi_dsc_tr(i, 3) = zero;
  }

  for (int i = 1; i <= n; ++i) {
    kent(i) = ntml(i) + 1;
    t_frac_tr(i, 2) = t_frac(i);
    zrzi_tr(i, 2) = zrzi(i);
    if (t_frac(i) > zero) {
      double w_s_ent = zero;
      const int k = ntml(i);
      if (std::fabs(dsl_sml(i)) >= rbl_eps) w_s_ent = fmin2(zero, -sls_inc(i, k) * dzl(i, k) / dsl_sml(i));
      we_lim(i, 2) = rho_mix(i, k + 1) * fmax2(zero, we_parm(i) + w_s_ent);
    } else {
      we_lim(i, 2) = zero;
    }
    kent_dsc(i) = ntdsc(i) + 1;
    t_frac_dsc_tr(i, 2) = t_frac_dsc(i);
    zrzi_dsc_tr(i, 2) = zrzi_dsc(i);
    if (t_frac_dsc(i) > zero) {
      double w_s_ent = zero;
      const int k = ntdsc(i);
      if (std::fabs(dsl_dsc(i)) >= rbl_eps) w_s_ent = fmin2(zero, -sls_inc(i, k) * dzl(i, k) / dsl_dsc(i));
      we_lim_dsc(i, 2) = rho_mix(i, k) * fmax2(zero, we_dsc_parm(i) + w_s_ent);
    } else {
      we_lim_dsc(i, 2) = zero;
    }
  }

  for (int i = 1; i <= n; ++i) {
    if (unstable(i)) {
      if (flux_grad == Locketal2000) {
        const double w_s_cubed = 0.25 * zh(i) * fb_surf(i);
        if (w_s_cubed > zero) {
          const double w_m = frpow(w_s_cubed + v_s(i) * v_s(i) * v_s(i), one_third);
          t1_sd(i) = 1.93 * ftl(i, 1) / (rhostar_gb(i) * w_m);
          q1_sd(i) = 1.93 * fqw(i, 1) / (rhostar_gb(i) * w_m);
          tv1_sd(i) = t(i, 1) * (one + c_virtual * q(i, 1) - qcl(i, 1) - qcf(i, 1)) * (bt(i, 1) * t1_sd(i) + bq(i, 1) * q1_sd(i));
          t1_sd(i) = fmax2(zero, t1_sd(i));
          q1_sd(i) = fmax2(zero, q1_sd(i));
          if (tv1_sd(i) <= zero) {
            tv1_sd(i) = zero;
            t1_sd(i) = zero;
            q1_sd(i) = zero;
          }
        }
        grad_t_adj(i) = fmin2(max_t_grad, a_grad_adj * t1_sd(i) / zh(i));
        grad_q_adj(i) = zero;
      } else {
        throw std::runtime_error("kmkhz_9c: flux_grad option not ported");
      }
    }
  }
}

}  // namespace lfric::physics
