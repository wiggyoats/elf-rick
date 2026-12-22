// bdy_expl2 (UM boundary_layer/bdy_expl2.f90), ported for the lfric_atm BOMEX configuration
// (Kprof non-local scheme, dyn_diag zi_l_cu, interp_local cf_dbdz, no Smagorinsky blending, formdrag
// not explicit stress, PC2 cloud with bimodal initiation, rh_crit_opt tke). Other options throw.
#include "science/physics_schemes/um/bdy_expl2.hpp"

#include <cfloat>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/btq_int.hpp"
#include "science/physics_schemes/um/ex_coef.hpp"
#include "science/physics_schemes/um/ex_flux_tq.hpp"
#include "science/physics_schemes/um/kmkh.hpp"
#include "science/physics_schemes/um/kmkhz_9c.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "jules/host/stochastic_physics_run_mod.hpp"
#include "science/physics_schemes/um/modules/turb_diff_mod.hpp"
#include "science/physics_schemes/um/modules/mixing_config_mod.hpp"
#include "science/physics_schemes/um/modules/cderived_mod.hpp"
#include "science/physics_schemes/um/modules/conversions_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/pc2_constants_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "jules/modules/jules_surface_mod.hpp"

namespace lfric::physics {

// fm_drag (UM boundary_layer/fm_drag.f90): orographic form drag stress profiles, formdrag == explicit_stress
static void fm_drag(int n, int land_pts, V1<int> land_index, int bl_levels, V2<double> u_p, V2<double> v_p,
                    V2<double> tl, V2<double> qw, V2<double> bt_gb, V2<double> bq_gb, V2<double> rho_wet_tq,
                    V2<double> z_uv, V2<double> z_tq, V1<double> z0m, V1<double> zh, V1<double> rib_surf,
                    V1<double> sil_orog_land, V2<double> tau_fd_x, V2<double> tau_fd_y) {
  using namespace jules_surface_mod;
  const double vkman = planet_constants_mod::vkman, g = planet_constants_mod::g;
  const double grcp = planet_constants_mod::grcp;
  const double ri_crit = 0.5;  // c_surf_mod
  // (fm_drag sets the module's orog_drag_param to the perturbed value with RP2b: the same at every use)
  const double orog_drag_param =
      stochastic_physics_run_mod::l_rp2 && stochastic_physics_run_mod::i_rp_scheme == stochastic_physics_run_mod::i_rp2b
          ? stochastic_physics_run_mod::orog_drag_param_rp[stochastic_physics_run_mod::rp_idx - 1]
          : jules_surface_mod::orog_drag_param;
  constexpr double alpha = 12.0, beta = 1.0, fd_decay = 0.3333, max_ht_scale = 300.0, min_ht_scale = 100.0;
  const double pi_squared = conversions_mod::pi * conversions_mod::pi;
  for (int k = 1; k <= bl_levels; ++k)
    for (int i = 1; i <= n; ++i) {
      tau_fd_x(i, k) = 0.0;
      tau_fd_y(i, k) = 0.0;
    }
  if (land_pts > 0) {
    std::vector<double> h_m(land_pts + 1), u_hm(land_pts + 1), v_hm(land_pts + 1), tl_hm(land_pts + 1),
        qw_hm(land_pts + 1), rib(land_pts + 1), db_surf(land_pts + 1), fp_x(land_pts + 1), fp_y(land_pts + 1);
    std::vector<int> k_for_buoy(land_pts + 1);
    (void)grcp; (void)g; (void)tl; (void)qw; (void)bt_gb; (void)bq_gb; (void)db_surf;
    for (int l = 1; l <= land_pts; ++l) {
      const int i = land_index(l);
      h_m[l] = fmin2(max_ht_scale, fd_decay * zh(i));
      h_m[l] = fmax2(min_ht_scale, h_m[l]);
      k_for_buoy[l] = 0;
      u_hm[l] = 0.0; v_hm[l] = 0.0; tl_hm[l] = 0.0; qw_hm[l] = 0.0; rib[l] = 0.0;
    }
    for (int k = 2; k <= bl_levels; ++k)
      for (int l = 1; l <= land_pts; ++l) {
        const int i = land_index(l);
        if (h_m[l] <= z_uv(i, k) && h_m[l] >= z_uv(i, k - 1)) {
          k_for_buoy[l] = k - 1;
          const double wta = (h_m[l] - z_uv(i, k - 1)) / (z_uv(i, k) - z_uv(i, k - 1));
          const double wtb = (z_uv(i, k) - h_m[l]) / (z_uv(i, k) - z_uv(i, k - 1));
          u_hm[l] = wta * u_p(i, k) + wtb * u_p(i, k - 1);
          v_hm[l] = wta * v_p(i, k) + wtb * v_p(i, k - 1);
        }
      }
    // fd_stability_dep == use_bulk_ri (2) is not an LFRic option (only none, surf_ri)
    for (int l = 1; l <= land_pts; ++l) {
      const int i = land_index(l);
      double rib_fn;
      if (fd_stability_dep >= 1) {
        rib_fn = 1.0 - rib_surf(i) / ri_crit;
        if (rib_fn > 1.0) rib_fn = 1.0;
        if (rib_fn < 0.0) rib_fn = 0.0;
      } else {
        rib_fn = 1.0;
      }
      const double zeta = std::log(h_m[l] / z0m(i));
      double tausx = u_hm[l] * std::sqrt(u_hm[l] * u_hm[l] + v_hm[l] * v_hm[l]);
      double tausy = v_hm[l] * std::sqrt(u_hm[l] * u_hm[l] + v_hm[l] * v_hm[l]);
      const double fp_x_steep = 0.5 * rho_wet_tq(i, 1) * orog_drag_param * sil_orog_land(l) * rib_fn * tausx;
      const double fp_y_steep = 0.5 * rho_wet_tq(i, 1) * orog_drag_param * sil_orog_land(l) * rib_fn * tausy;
      tausx = (vkman / zeta) * (vkman / zeta) * tausx;
      tausy = (vkman / zeta) * (vkman / zeta) * tausy;
      const double fp_x_low = rho_wet_tq(i, 1) * alpha * beta * pi_squared * sil_orog_land(l) * sil_orog_land(l) * rib_fn * tausx;
      const double fp_y_low = rho_wet_tq(i, 1) * alpha * beta * pi_squared * sil_orog_land(l) * sil_orog_land(l) * rib_fn * tausy;
      fp_x[l] = fmin2(fp_x_low, fp_x_steep);
      fp_y[l] = fmin2(fp_y_low, fp_y_steep);
      tau_fd_x(i, 1) = fp_x[l];
      tau_fd_y(i, 1) = fp_y[l];
    }
    for (int k = 2; k <= bl_levels; ++k)
      for (int l = 1; l <= land_pts; ++l) {
        const int i = land_index(l);
        const double height_fac = std::exp(fmin2(z_tq(i, k - 1) / h_m[l], 80.0));
        tau_fd_x(i, k) = tau_fd_x(i, 1) / height_fac;
        tau_fd_y(i, k) = tau_fd_y(i, 1) / height_fac;
      }
  }
}

void bdy_expl2(int n, int bl_levels, int land_pts, V1<int> land_index, V2<double> p_theta_levels,
               V2<double> r_theta_levels, V2<double> u_p, V2<double> v_p, V1<double> u_0_px, V1<double> v_0_px,
               V2<double> rho_mix, V2<double> rho_wet_tq, V2<double> rho_mix_tq, V2<double> dzl_charney,
               V2<double> rdz, V2<double> rdz_charney_grid, V2<double> z_tq, V2<double> z_uv, V1<double> rhostar,
               V2<double> bt, V2<double> bq, V2<double> bt_cld, V2<double> bq_cld, V2<double> bt_gb,
               V2<double> bq_gb, V2<double> a_qs, V2<double> a_dqsdt, V2<double> dqsdt, V1<double> recip_l_mo_sea,
               V1<double> flandg, V1<double> rib_gb, V1<double> sil_orog_land, V1<double> z0m_eff_gb,
               V2<double> cf_bulk, V2<double> q, V2<double> qcf, V2<double> qcl, V2<double> t, V2<double> qw,
               V2<double> tl, V3<double> rad_hr, V3<double> micro_tends, V1<double> fb_surf, V1<double> u_s,
               V1<double> pstar, V1<double> tstar, V1<double> zh_prev, V1<double> zhpar, V1<double> z_lcl,
               V1<double> ho2r2_orog, V1<double> sd_orog, V1<double> delta_smag, V1<double> max_diff,
               V2<double> rneutml_sq, V2<double> visc_m, V2<double> visc_h, BLDiag& BL_diag, V1<double> zh,
               V1<double> dzh, V1<int> ntml, V1<int> ntpar, V1<int> l_shallow, V1<int> cumulus, V2<double> fqw,
               V2<double> ftl, V2<double> rhokh, V2<double> rhokm, V2<double> w, V2<double> etadot, V1<double> t1_sd,
               V1<double> q1_sd, V2<double> tau_fd_x, V2<double> tau_fd_y, V2<double> f_ngstress, V1<double> zhnl,
               V1<double> shallowc, V1<double> cu_over_orog, V1<double> bl_type_1, V1<double> bl_type_2,
               V1<double> bl_type_3, V1<double> bl_type_4, V1<double> bl_type_5, V1<double> bl_type_6,
               V1<double> bl_type_7, V2<double> bl_w_var, V1<int> kent, V2<double> we_lim, V2<double> t_frac,
               V2<double> zrzi, V1<int> kent_dsc, V2<double> we_lim_dsc, V2<double> t_frac_dsc, V2<double> zrzi_dsc,
               V1<double> zhsc, V1<int> ntdsc, V1<int> nbdsc, V1<double> wstar, V1<double> wthvs, V1<double> uw0,
               V1<double> vw0, V2<double> rhcpt, V2<double> tgrad_bm, V2<double> mix_len_bm) {
  using namespace bl_option_mod;
  using namespace planet_constants_mod;
  using bl_option_mod::rmdi;
  (void)micro_tends; (void)rad_hr; (void)tstar; (void)pstar; (void)rhostar; (void)rib_gb; (void)sil_orog_land;
  (void)ho2r2_orog; (void)u_p; (void)v_p;
  constexpr int k_log_layr = 2;
  const double max_ri = 0.01 * std::sqrt(DBL_MAX);
  const double small_tke = 1.0e-6;
  const double g = planet_constants_mod::g;
  const double pref = planet_constants_mod::pref;
  const double kappa = planet_constants_mod::kappa;
  const int k_end = nlsizes_namelist_mod::model_levels;  // tdims%k_end

  if (idyndiag != DynDiag_ZL_CuOnly) throw std::runtime_error("bdy_expl2: idyndiag option not ported");
  if (l_use_surf_in_ri) throw std::runtime_error("bdy_expl2: l_use_surf_in_ri not ported");
  if (sg_orog_mixing != off && sg_orog_mixing != sg_shear && sg_orog_mixing != sg_shear_enh_lambda)
    throw std::runtime_error("bdy_expl2: sg_orog_mixing extended_tail not ported");
  if (local_fa != to_sharp_across_1km && local_fa != free_trop_layers && local_fa != smooth_to_bdys)
    throw std::runtime_error("bdy_expl2: local_fa not ported");
  if (cloud_inputs_mod::i_rhcpt != cloud_inputs_mod::rhcpt_tke_based && cloud_inputs_mod::i_rhcpt != cloud_inputs_mod::imdi_rhcpt &&
      cloud_inputs_mod::i_rhcpt != cloud_inputs_mod::rhcpt_off)
    throw std::runtime_error("bdy_expl2: i_rhcpt option not ported");
  if (!gen_phys_inputs_mod::l_mr_physics) throw std::runtime_error("bdy_expl2: l_mr_physics false not ported");
  if (!BL_diag.l_tke) throw std::runtime_error("bdy_expl2: l_tke false not ported");

  A1<int> dynamic_bl_diag(1, n), ntml_save(1, n), ntml_local(1, n), ntml_nl(1, n), sml_disc_inv(1, n),
      dsc_disc_inv(1, n), kplume(1, n), unstable(1, n), dsc(1, n), coupled(1, n), topbl(1, n);
  A2<double> weight_1dbl(1, n, 1, bl_levels), weight_1dbl_rho(1, n, 1, bl_levels);
  A2<double> a_dqsdtm(1, n, 1, bl_levels), a_qsm(1, n, 1, bl_levels), bqm(1, n, 1, bl_levels),
      bqm_cld(1, n, 1, bl_levels), btm(1, n, 1, bl_levels), btm_cld(1, n, 1, bl_levels);
  A2<double> dsldz(1, n, 1, bl_levels), dsldz_ga(1, n, 1, bl_levels), dqwdz(1, n, 1, bl_levels),
      dbdz(1, n, 2, bl_levels), dbdz_ga(1, n, 2, bl_levels), dvdzm(1, n, 2, bl_levels), ri(1, n, 2, bl_levels),
      ri_ga(1, n, 2, bl_levels), dsldzm(1, n, 2, bl_levels), dqwdzm(1, n, 2, bl_levels),
      supersat(1, n, 1, bl_levels), dbdz_rh(1, n, 1, bl_levels), dbdz_ga_rh(1, n, 1, bl_levels);
  A1<double> grad_t_adj(1, n), grad_q_adj(1, n), qs_tl(1, n), sigma_h(1, n), qsw_arr(1, n), sgm(1, n),
      max_rhcpt(1, n), min_rhcpt(1, n);

  for (int i = 1; i <= n; ++i) {
    dynamic_bl_diag(i) = 0;
    ntml_save(i) = ntml(i);
  }
  for (int k = 1; k <= bl_levels; ++k)
    for (int i = 1; i <= n; ++i) {
      weight_1dbl(i, k) = one;
      weight_1dbl_rho(i, k) = one;
    }

  btq_int(n, bl_levels, z_tq, z_uv, bq, bt, bq_cld, bt_cld, a_qs, a_dqsdt, bqm, btm, bqm_cld, btm_cld, a_qsm, a_dqsdtm);

  for (int i = 1; i <= n; ++i) grad_t_adj(i) = fmin2(max_t_grad, a_grad_adj * t1_sd(i) / zh_prev(i));

  for (int k = 2; k <= bl_levels; ++k)
    for (int i = 1; i <= n; ++i) {
      dsldz(i, k) = (tl(i, k) - tl(i, k - 1)) * rdz_charney_grid(i, k) + grcp;
      dsldz_ga(i, k) = dsldz(i, k);
      if (z_tq(i, k) <= zh_prev(i)) dsldz_ga(i, k) = dsldz_ga(i, k) - grad_t_adj(i);
      dqwdz(i, k) = (qw(i, k) - qw(i, k - 1)) * rdz_charney_grid(i, k);
    }
  // .not. l_use_surf_in_ri
  for (int i = 1; i <= n; ++i) {
    dsldz(i, 1) = dsldz(i, 2);
    dsldz_ga(i, 1) = dsldz_ga(i, 2);
    dqwdz(i, 1) = dqwdz(i, 2);
  }

  if (i_interp_local == i_interp_local_gradients) {
    // interpolate gradients to theta-levels, then calculate dbdz on theta-levels (dbdz(k) is on theta-level k-1)
    for (int k = 2; k <= bl_levels; ++k)
      for (int i = 1; i <= n; ++i) {
        const double weight1 = z_uv(i, k) - z_uv(i, k - 1);
        const double weight2 = z_tq(i, k - 1) - z_uv(i, k - 1);
        const double weight3 = z_uv(i, k) - z_tq(i, k - 1);
        dsldzm(i, k) = weight2 * dsldz(i, k) + weight3 * dsldz(i, k - 1);
        dqwdzm(i, k) = weight2 * dqwdz(i, k) + weight3 * dqwdz(i, k - 1);
        dbdz(i, k) = g * (bt_gb(i, k - 1) * dsldzm(i, k) + bq_gb(i, k - 1) * dqwdzm(i, k)) / weight1;
        const double dsldzm_ga = weight2 * dsldz_ga(i, k) + weight3 * dsldz_ga(i, k - 1);
        dbdz_ga(i, k) = g * (bt_gb(i, k - 1) * dsldzm_ga + bq_gb(i, k - 1) * dqwdzm(i, k)) / weight1;
        dsldzm(i, k) = dsldzm(i, k) / weight1;
        dqwdzm(i, k) = dqwdzm(i, k) / weight1;
      }
    // .not. l_use_surf_in_ri: overwrite element 2 with the level 1 to 2 gradients
    {
      const int k = 2;
      for (int i = 1; i <= n; ++i) {
        dbdz(i, k) = g * (bt_gb(i, k - 1) * dsldz(i, k) + bq_gb(i, k - 1) * dqwdz(i, k));
        dbdz_ga(i, k) = g * (bt_gb(i, k - 1) * dsldz_ga(i, k) + bq_gb(i, k - 1) * dqwdz(i, k));
      }
    }
  } else {  // i_interp_local == i_interp_local_cf_dbdz
    for (int k = 1; k <= bl_levels; ++k) {
      qsat_mix(&qs_tl(1), &tl(1, k), &p_theta_levels(1, k), n);
      for (int i = 1; i <= n; ++i) supersat(i, k) = a_qs(i, k) * (qw(i, k) - qs_tl(i));
    }
    for (int k = 2; k <= bl_levels; ++k)
      for (int i = 1; i <= n; ++i) {
        const double frac_sat = fmin2(cf_bulk(i, k - 1), cf_bulk(i, k));
        const double frac_dry = one - fmax2(cf_bulk(i, k - 1), cf_bulk(i, k));
        const double frac_edg = one - (frac_sat + frac_dry);
        double frac_lev;
        if (cf_bulk(i, k - 1) > cf_bulk(i, k)) {
          const double qc_tot = (qcl(i, k - 1) + qcf(i, k - 1)) / cf_bulk(i, k - 1);
          if (supersat(i, k - 1) - supersat(i, k) > qc_tot) frac_lev = qc_tot / (supersat(i, k - 1) - supersat(i, k));
          else frac_lev = one;
        } else if (cf_bulk(i, k) > cf_bulk(i, k - 1)) {
          const double qc_tot = (qcl(i, k) + qcf(i, k)) / cf_bulk(i, k);
          if (supersat(i, k) - supersat(i, k - 1) > qc_tot) frac_lev = qc_tot / (supersat(i, k) - supersat(i, k - 1));
          else frac_lev = one;
        } else {
          frac_lev = zero;
        }
        const double weight2 = frac_sat + frac_lev * frac_edg;
        const double weight1 = (z_uv(i, k) - z_tq(i, k - 1)) / (z_tq(i, k) - z_tq(i, k - 1));
        const double bt_rh = weight2 * ((one - weight1) * bt_cld(i, k - 1) + weight1 * bt_cld(i, k)) +
                             (one - weight2) * ((one - weight1) * bt(i, k - 1) + weight1 * bt(i, k));
        const double bq_rh = weight2 * ((one - weight1) * bq_cld(i, k - 1) + weight1 * bq_cld(i, k)) +
                             (one - weight2) * ((one - weight1) * bq(i, k - 1) + weight1 * bq(i, k));
        dbdz_rh(i, k) = g * (bt_rh * dsldz(i, k) + bq_rh * dqwdz(i, k));
        dbdz_ga_rh(i, k) = g * (bt_rh * dsldz_ga(i, k) + bq_rh * dqwdz(i, k));
      }
    for (int i = 1; i <= n; ++i) {
      dbdz_rh(i, 1) = g * (bt_gb(i, 1) * dsldz(i, 1) + bq_gb(i, 1) * dqwdz(i, 1));
      dbdz_ga_rh(i, 1) = g * (bt_gb(i, 1) * dsldz_ga(i, 1) + bq_gb(i, 1) * dqwdz(i, 1));
    }
    for (int k = 2; k <= bl_levels; ++k)
      for (int i = 1; i <= n; ++i) {
        const double weight1 = (z_tq(i, k - 1) - z_uv(i, k - 1)) / (z_uv(i, k) - z_uv(i, k - 1));
        dbdz(i, k) = (one - weight1) * dbdz_rh(i, k - 1) + weight1 * dbdz_rh(i, k);
        dbdz_ga(i, k) = (one - weight1) * dbdz_ga_rh(i, k - 1) + weight1 * dbdz_ga_rh(i, k);
        dsldzm(i, k) = (one - weight1) * dsldz(i, k - 1) + weight1 * dsldz(i, k);
        dqwdzm(i, k) = (one - weight1) * dqwdz(i, k - 1) + weight1 * dqwdz(i, k);
      }
  }

  if (!turb_diff_mod::l_subfilter_vert) {
    for (int k = 2; k <= bl_levels; ++k)
      for (int i = 1; i <= n; ++i) {
        const double dzu = u_p(i, k) - u_p(i, k - 1);
        const double dzv = v_p(i, k) - v_p(i, k - 1);
        dvdzm(i, k) = fmax2(1.0e-12, std::sqrt(dzu * dzu + dzv * dzv) * rdz(i, k));
      }
  } else {
    // the 3D shear the Smagorinsky scheme computed (not a single-column model)
    for (int k = 2; k <= bl_levels; ++k)
      for (int i = 1; i <= n; ++i) dvdzm(i, k) = fmax2(1.0e-12, visc_m(i, k - 1));
  }

  A2<double> rmlmax2(1, n, 1, bl_levels);
  if (turb_diff_mod::l_subfilter_horiz || turb_diff_mod::l_subfilter_vert) {
    if (mixing_config_mod::smag_l_calc == mixing_config_mod::smag_l_calc_use_geo) {
      for (int k = 1; k <= bl_levels; ++k)
        for (int i = 1; i <= n; ++i)
          rmlmax2(i, k) = frpow(delta_smag(i) * delta_smag(i) * dzl_charney(i, k), one_third);
    } else {
      for (int k = 1; k <= bl_levels; ++k)
        for (int i = 1; i <= n; ++i) rmlmax2(i, k) = delta_smag(i);
    }
    namespace rp = stochastic_physics_run_mod;
    const double cs = rp::l_rp2 && rp::i_rp_scheme == rp::i_rp2b ? rp::cs_rp[rp::rp_idx - 1] : turb_diff_mod::mix_factor;
    for (int k = 1; k <= bl_levels; ++k)
      for (int i = 1; i <= n; ++i) rmlmax2(i, k) = fipow(cs * rmlmax2(i, k), 2);
    const double vkman_s = planet_constants_mod::vkman;
    for (int k = 1; k <= bl_levels; ++k)
      for (int i = 1; i <= n; ++i)
        rneutml_sq(i, k) = one / (one / fipow(vkman_s * (z_tq(i, k) + z0m_eff_gb(i)), 2) + one / rmlmax2(i, k));
  }

  for (int i = 1; i <= n; ++i) sigma_h(i) = zero;
  for (int l = 1; l <= land_pts; ++l) {
    const int il = land_index(l);
    sigma_h(il) = fmin2(sd_orog(l), 300.0);
  }

  // enhance resolved shear through unresolved subgrid drainage flows
  if (sg_orog_mixing == sg_shear || sg_orog_mixing == sg_shear_enh_lambda) {
    for (int k = 2; k <= bl_levels; ++k)
      for (int i = 1; i <= n; ++i) {
        if (sigma_h(i) > one) {
          const double zpr = z_tq(i, k - 1) / sigma_h(i);
          const double weight1 = one_half * (one - std::tanh(4.0 * (zpr - one)));
          const double slope = one / std::sqrt(25.0 + fipow(h_scale / sigma_h(i), 2));
          dvdzm(i, k) = fmax2(dvdzm(i, k), weight1 * slope * t_drain * dbdz(i, k));
        }
      }
  }

  A2<double> ri_work(1, n, 2, bl_levels);
  for (int k = 2; k <= bl_levels; ++k)
    for (int i = 1; i <= n; ++i) {
      ri(i, k) = dbdz(i, k) / (dvdzm(i, k) * dvdzm(i, k));
      ri(i, k) = fmax2(fmin2(ri(i, k), max_ri), -max_ri);
      ri_ga(i, k) = dbdz_ga(i, k) / (dvdzm(i, k) * dvdzm(i, k));
    }
  (void)ri_work; (void)ri_ga;
  if (BL_diag.l_gradrich)
    for (int k = 2; k <= bl_levels; ++k)
      for (int i = 1; i <= n; ++i) BL_diag.gradrich(i, k) = ri(i, k);

  if (jules_surface_mod::formdrag == jules_surface_mod::explicit_stress) {
    fm_drag(n, land_pts, land_index, bl_levels, u_p, v_p, tl, qw, bt_gb, bq_gb, rho_wet_tq, z_uv, z_tq, z0m_eff_gb,
            zh_prev, rib_gb, sil_orog_land, tau_fd_x, tau_fd_y);
  }

  // Obukhov length, its magnitude limited
  if (BL_diag.l_oblen) {
    constexpr double max_abs_obkhov = 1.0e6;
    const double vkman_o = planet_constants_mod::vkman;
    for (int i = 1; i <= n; ++i) {
      BL_diag.oblen(i) = u_s(i) * u_s(i) * u_s(i);
      if (BL_diag.oblen(i) < max_abs_obkhov * std::fabs(vkman_o * fb_surf(i)))
        BL_diag.oblen(i) = -BL_diag.oblen(i) / (vkman_o * fb_surf(i));
      else
        BL_diag.oblen(i) = -fsign(max_abs_obkhov, fb_surf(i));
    }
  }

  for (int i = 1; i <= n; ++i) {
    if (fb_surf(i) < zero) {
      cumulus(i) = 0;
      l_shallow(i) = 0;
      ntml(i) = 1;
      zh(i) = z_uv(i, 2);
      dzh(i) = rmdi;
    }
  }

  // idyndiag == DynDiag_ZL_CuOnly (l_fix_dyndiag is always .true. from um_physics_init)
  for (int i = 1; i <= n; ++i) {
    if (cumulus(i) && flandg(i) < 0.01) {
      const int ntop = ntpar(i) < bl_levels - 1 ? ntpar(i) : bl_levels - 1;
      const double z_scale = fmin2(3000.0, z_uv(i, ntop + 1));
      if (-z_scale * recip_l_mo_sea(i) < near_neut_z_on_l) {
        dynamic_bl_diag(i) = 1;
        cumulus(i) = 0;
        l_shallow(i) = 0;
        ntml(i) = 1;  // (l_fix_dyndiag; ntop can be very high, a spuriously deep well-mixed layer)
        zh(i) = z_uv(i, ntml(i) + 1);
      }
    }
  }

  for (int i = 1; i <= n; ++i) ntml_nl(i) = ntml(i);

  double zmaxb_for_dsc, zmaxt_for_dsc;
  if (nl_bl_levels < bl_levels) {
    zmaxb_for_dsc = 1.0e10;
    zmaxt_for_dsc = zmaxb_for_dsc;
    for (int i = 1; i <= n; ++i)
      if (ntml_nl(i) > nl_bl_levels - 1) {
        ntml_nl(i) = nl_bl_levels - 1;
        zh(i) = z_uv(i, ntml_nl(i) + 1);
      }
  } else {
    // (kmkhz_9c is given nl_bl_levels as its bl_levels: more than bl_levels would read past the arrays)
    if (nl_bl_levels > bl_levels) throw std::runtime_error("bdy_expl2: nl_bl_levels > bl_levels");
    zmaxb_for_dsc = 2500.0;
    zmaxt_for_dsc = 3000.0;
  }

  A2<double> rhokmz(1, n, 2, bl_levels), rhokhz(1, n, 2, bl_levels), rhokm_top(1, n, 2, bl_levels),
      rhokh_top(1, n, 2, bl_levels), tke_nl(1, n, 2, bl_levels), tke_loc(1, n, 2, bl_levels),
      rhof2(1, n, 2, bl_levels), rhofsc(1, n, 2, bl_levels), ft_nt(1, n, 1, bl_levels + 1),
      fq_nt(1, n, 1, bl_levels + 1);
  for (int k = 2; k <= bl_levels; ++k)
    for (int i = 1; i <= n; ++i) {
      ftl(i, k) = zero;
      fqw(i, k) = zero;
      rhokmz(i, k) = zero;
      rhokhz(i, k) = zero;
      rhokm_top(i, k) = zero;
      rhokh_top(i, k) = zero;
      tke_nl(i, k) = zero;
      tke_loc(i, k) = zero;
      f_ngstress(i, k) = zero;
      rhof2(i, k) = zero;
      rhofsc(i, k) = zero;
      ft_nt(i, k) = zero;
      fq_nt(i, k) = zero;
    }
  A1<double> tothf_zh(1, n), tothf_zhsc(1, n), totqf_zh(1, n), totqf_zhsc(1, n), ft_nt_dscb(1, n), fq_nt_dscb(1, n),
      zh_local(1, n), zdsc_base(1, n);
  for (int i = 1; i <= n; ++i) {
    ft_nt(i, 1) = zero;
    fq_nt(i, 1) = zero;
    tothf_zh(i) = zero;
    tothf_zhsc(i) = zero;
    totqf_zh(i) = zero;
    totqf_zhsc(i) = zero;
    ft_nt_dscb(i) = zero;
    fq_nt_dscb(i) = zero;
    zhnl(i) = zh(i);
  }

  if (non_local_bl == on) {
  kmkhz_9c(n, nl_bl_levels, BL_diag, p_theta_levels, rho_wet_tq, rho_mix, rho_mix_tq, t, q, qcl, qcf, cf_bulk, qw, tl,
           dzl_charney, rdz_charney_grid, z_tq, z_uv, rad_hr, micro_tends, bt, bq, btm, bqm, dqsdt, btm_cld, bqm_cld,
           a_qs, a_qsm, a_dqsdtm, u_s, fb_surf, rhostar, ntpar, zh_prev, zhpar, z_lcl, zmaxb_for_dsc, zmaxt_for_dsc,
           l_shallow, ftl, fqw, zhnl, dzh, cumulus, ntml_nl, w, etadot, t1_sd, q1_sd, rhokmz, rhokhz, rhokm_top,
           rhokh_top, zhsc, zdsc_base, unstable, dsc, coupled, sml_disc_inv, dsc_disc_inv, ntdsc, nbdsc, f_ngstress,
           tke_nl, grad_t_adj, grad_q_adj, rhof2, rhofsc, ft_nt, fq_nt, ft_nt_dscb, fq_nt_dscb, tothf_zh, tothf_zhsc,
           totqf_zh, totqf_zhsc, kent, we_lim, t_frac, zrzi, kent_dsc, we_lim_dsc, t_frac_dsc, zrzi_dsc, kplume);
  } else {
    // not non_local_bl: all variables from the non-local scheme set to zero or "off"
    for (int i = 1; i <= n; ++i) {
      unstable(i) = (fb_surf(i) > zero);
      cumulus(i) = 0;
      l_shallow(i) = 0;
      sml_disc_inv(i) = 0;
      ntpar(i) = 0;
      ntml_nl(i) = -1;
      zhnl(i) = zero;
      dzh(i) = zero;
      grad_t_adj(i) = zero;
      grad_q_adj(i) = zero;
      dsc(i) = 0;
      dsc_disc_inv(i) = 0;
      ntdsc(i) = 0;
      nbdsc(i) = 0;
      zhsc(i) = zero;
      zdsc_base(i) = zero;
      coupled(i) = 0;
      kent(i) = 2;
      kent_dsc(i) = 2;
      kplume(i) = 1;
    }
    for (int ient = 1; ient <= 3; ++ient)
      for (int i = 1; i <= n; ++i) {
        t_frac(i, ient) = zero;
        zrzi(i, ient) = zero;
        we_lim(i, ient) = zero;
        t_frac_dsc(i, ient) = zero;
        zrzi_dsc(i, ient) = zero;
        we_lim_dsc(i, ient) = zero;
      }
  }

  A1<double> cumulus_cth(1, n);
  for (int i = 1; i <= n; ++i) cumulus_cth(i) = zero;
  if (blending_option == blend_cth_shcu_only) {
    // the cloud-top height (from cf_bulk) of cumulus above the mixed layer: the blending's length scale where the
    // convection is shallow
    std::vector<char> cloud_base_found(std::size_t(n) + 1, 0), cloud_top_found(std::size_t(n) + 1, 0);
    for (int k = 3; k <= bl_levels - 1; ++k)
      for (int i = 1; i <= n; ++i) {
        if (cumulus(i) && k > ntml(i) + 1 && !cloud_base_found[i] && cf_bulk(i, k) > sc_cftol) cloud_base_found[i] = 1;
        if (cloud_base_found[i] && !cloud_top_found[i] && cf_bulk(i, k + 1) < sc_cftol) {
          cloud_top_found[i] = 1;
          cumulus_cth(i) = z_uv(i, k + 1);
        }
      }
  }

  A2<double> elm(1, n, 2, bl_levels), elh(1, n, 2, bl_levels), elh_rho(1, n, 2, bl_levels), rhokh_th(1, n, 1, bl_levels),
      fm_3d(1, n, 1, bl_levels), fh_3d(1, n, 1, bl_levels);
  double lambda_min = uninit_value<double>();
  ex_coef(n, bl_levels, k_log_layr, BL_diag, sigma_h, flandg, dvdzm, ri, rho_wet_tq, z_uv, z_tq, z0m_eff_gb, zhnl, zhpar,
          zhsc, zdsc_base, ntpar, ntml_nl, ntdsc, nbdsc, cumulus_cth, rmlmax2, rneutml_sq, delta_smag, cumulus,
          weight_1dbl, lambda_min, zh_local, ntml_local, elm, elh, elh_rho, rhokm, rhokh_th, fm_3d, fh_3d, tke_loc);

  for (int k = 2; k <= bl_levels; ++k)
    for (int i = 1; i <= n; ++i) {
      const double weight1 = z_tq(i, k) - z_tq(i, k - 1);
      const double weight2 = z_tq(i, k) - z_uv(i, k);
      const double weight3 = z_uv(i, k) - z_tq(i, k - 1);
      if (k == bl_levels) {
        rhokh(i, k) = (weight2 / weight1) * rhokh_th(i, k);
        if (blending_option != off) weight_1dbl_rho(i, k) = (weight2 / weight1) * weight_1dbl(i, k);
      } else {
        rhokh(i, k) = (weight3 / weight1) * rhokh_th(i, k + 1) + (weight2 / weight1) * rhokh_th(i, k);
        if (blending_option != off)
          weight_1dbl_rho(i, k) = (weight3 / weight1) * weight_1dbl(i, k + 1) + (weight2 / weight1) * weight_1dbl(i, k);
      }
      if (local_fa == free_trop_layers || local_fa == smooth_to_bdys) {
        // elh is already included in rhokh_th, so elh_rho is not applied here
      } else if ((sbl_op != equilibrium_sbl) || (fb_surf(i) > zero)) {
        if (sg_orog_mixing == sg_shear_enh_lambda) {
          // reinstate the UKV drainage flow bug here: lambdah was not enhanced as intended (and as done in ex_coef)
          const double vkman = planet_constants_mod::vkman;
          const double par_mezcla = stochastic_physics_run_mod::l_rp2
                                        ? stochastic_physics_run_mod::par_mezcla_rp[stochastic_physics_run_mod::rp_idx - 1]
                                        : 0.15;
          double lambdah = fmax2(lambda_min, par_mezcla * zh_local(i));
          if (k >= ntml_local(i) + 2) lambdah = lambda_min;
          if (k <= k_log_layr) {
            const double vkz = vkman * (z_tq(i, k) - z_tq(i, k - 1));
            const double f_log = std::log((z_tq(i, k) + z0m_eff_gb(i)) / (z_tq(i, k - 1) + z0m_eff_gb(i)));
            elh_rho(i, k) = vkz / (f_log + vkz / lambdah);
          } else {
            const double vkz = vkman * (z_uv(i, k) + z0m_eff_gb(i));
            elh_rho(i, k) = vkz / (one + vkz / lambdah);
          }
        }
        rhokh(i, k) = elh_rho(i, k) * rhokh(i, k);
      }
      // l_mr_physics
      rhokh(i, k) = rho_mix(i, k) * rhokh(i, k);
    }

  for (int i = 1; i <= n; ++i) {
    if (!cumulus(i) && (ntml_local(i) > ntml_nl(i) + 1 || ntml_nl(i) == 1)) {
      ntml(i) = ntml_local(i);
      sml_disc_inv(i) = 0;
    } else {
      ntml(i) = ntml_nl(i);
    }
    if (ntml_local(i) > ntdsc(i) + 1) {
      dsc_disc_inv(i) = 0;
      ntdsc(i) = 0;
      nbdsc(i) = 0;
      zhsc(i) = zero;
      dsc(i) = 0;
      coupled(i) = 0;
    }
  }

  if (BL_diag.l_weight1d)
    for (int k = 1; k <= bl_levels; ++k)
      for (int i = 1; i <= n; ++i) BL_diag.weight1d(i, k) = weight_1dbl(i, k);

  kmkh(n, bl_levels, BL_diag, ntml, cumulus, ntdsc, sml_disc_inv, dsc_disc_inv, weight_1dbl, weight_1dbl_rho, rhokm,
       rhokh, rhokmz, rhokhz, rhokm_top, rhokh_top, tke_loc);

  // BL_diag%l_tke
  for (int k = 2; k <= bl_levels; ++k)
    for (int i = 1; i <= n; ++i) {
      tke_nl(i, k) = weight_1dbl(i, k) * 1.5 * tke_nl(i, k) / rho_wet_tq(i, k - 1);
      BL_diag.tke(i, k) = fmax2(tke_loc(i, k), tke_nl(i, k));
      BL_diag.tke(i, k) = tke_diag_fac * BL_diag.tke(i, k);
    }
  if (!improved_tke_diag)
    for (int k = 2; k <= bl_levels; ++k)
      for (int i = 1; i <= n; ++i) BL_diag.tke(i, k) = fmin2(max_tke, BL_diag.tke(i, k));

  if (cloud_inputs_mod::i_bm_ez_opt == cloud_inputs_mod::i_bm_ez_entpar) {
    // mixing-length for the bimodal cloud scheme, using Km and TKE
    constexpr double bm_tiny = pc2_constants_mod::bm_tiny;
    for (int k = 1; k <= bl_levels - 1; ++k)
      for (int i = 1; i <= n; ++i) {
        if (BL_diag.tke(i, k + 1) > 0.0)
          mix_len_bm(i, k) = fmax2((rhokm(i, k + 1) / rho_wet_tq(i, k)) / std::sqrt(two_thirds * BL_diag.tke(i, k + 1)), bm_tiny);
        else
          mix_len_bm(i, k) = bm_tiny;
      }
    for (int i = 1; i <= n; ++i) {
      int k;
      if (sml_disc_inv(i) > 0 && ntml_nl(i) > 1) {
        k = ntml_nl(i) + 1;
        if (zhnl(i) < z_uv(i, k)) k = k - 1;
        if (zhnl(i) > z_uv(i, k + 1)) k = k + 1;
        const double weight1 = (zhnl(i) - z_uv(i, k)) / (z_uv(i, k + 1) - z_uv(i, k));
        mix_len_bm(i, k) = mix_len_bm(i, k) + weight1 * fmax2(one_half * mix_len_bm(i, k - 1) - mix_len_bm(i, k), zero);
      }
      if (dsc_disc_inv(i) > 0 && ntdsc(i) > 1) {
        k = ntdsc(i) + 1;
        if (zhsc(i) < z_uv(i, k)) k = k - 1;
        if (zhsc(i) > z_uv(i, k + 1)) k = k + 1;
        const double weight1 = (zhsc(i) - z_uv(i, k)) / (z_uv(i, k + 1) - z_uv(i, k));
        mix_len_bm(i, k) = mix_len_bm(i, k) + weight1 * fmax2(one_half * mix_len_bm(i, k - 1) - mix_len_bm(i, k), zero);
      }
    }
    for (int k = bl_levels; k <= k_end; ++k)
      for (int i = 1; i <= n; ++i) mix_len_bm(i, k) = bm_tiny;
  }

  // l_subgrid_qcl_mp (turb_gen_mixph) or PC2 with bimodal initiation
  if (mphys_inputs_mod::l_subgrid_qcl_mp || cv_run_mod::l_wvar_for_conv || cloud_inputs_mod::i_cld_vn == 3 ||
      (cloud_inputs_mod::i_cld_vn == cloud_inputs_mod::i_cld_pc2 && cloud_inputs_mod::i_pc2_init_method == 2)) {
    for (int k = 2; k <= k_end + 1; ++k)
      for (int i = 1; i <= n; ++i) bl_w_var(i, k) = 1.0e-12;
    for (int k = 2; k <= bl_levels; ++k)
      for (int i = 1; i <= n; ++i)
        if (BL_diag.tke(i, k) > 1.0e-12) bl_w_var(i, k) = two_thirds * BL_diag.tke(i, k);
  }

  if (improved_tke_diag)
    for (int k = 2; k <= bl_levels; ++k)
      for (int i = 1; i <= n; ++i) BL_diag.tke(i, k) = fmin2(max_tke, BL_diag.tke(i, k));

  for (int i = 1; i <= n; ++i) {
    int kp = 2;
    while (kp < bl_levels && rhokmz(i, kp + 1) > rhokmz(i, kp)) kp = kp + 1;
    for (int k = 2; k <= kp - 1; ++k) BL_diag.tke(i, k) = fmax2(tke_loc(i, k), tke_nl(i, kp));
  }

  if (blending_option != off && turb_diff_mod::l_blend_isotropic) {
    // the blended diffusion coefficients for the Smagorinsky scheme too
    const auto except_cu = [&](int i) { return blending_option == blend_except_cu && cumulus(i) && ntdsc(i) == 0; };
    for (int k = 1; k <= bl_levels - 1; ++k)
      for (int i = 1; i <= n; ++i) {
        if (except_cu(i)) {
          visc_m(i, k) = visc_m(i, k) * rneutml_sq(i, k) * fm_3d(i, k + 1);
          visc_h(i, k) = visc_h(i, k) * rneutml_sq(i, k) * fh_3d(i, k + 1);
          if (k == bl_levels - 1) {
            visc_m(i, k + 1) = visc_m(i, k + 1) * rneutml_sq(i, k + 1);
            visc_h(i, k + 1) = visc_h(i, k + 1) * rneutml_sq(i, k + 1);
          }
        } else {
          visc_m(i, k) = rhokm(i, k + 1) / rho_wet_tq(i, k);
        }
      }
    for (int k = 1; k <= bl_levels - 1; ++k)
      for (int i = 1; i <= n; ++i) {
        if (except_cu(i)) continue;
        if (k > 1) {
          const double weight1 = z_uv(i, k + 1) - z_uv(i, k);
          const double weight2 = z_tq(i, k) - z_uv(i, k);
          const double weight3 = z_uv(i, k + 1) - z_tq(i, k);
          visc_h(i, k) = (weight2 * (rhokh(i, k + 1) / rho_mix(i, k + 1)) + weight3 * (rhokh(i, k) / rho_mix(i, k))) / weight1;
        } else {
          visc_h(i, k) = rhokh_th(i, k + 1) / rho_wet_tq(i, k);
        }
      }
  } else if (turb_diff_mod::l_subfilter_horiz || turb_diff_mod::l_subfilter_vert) {
    // visc_m, visc_h on entry are the shear; now lambda^2*S*FM and lambda^2*S*FH
    if (turb_diff_mod::l_subfilter_vert) throw std::runtime_error("bdy_expl2: 3d_smag (sub-filter vertical, no blending) not ported");
    for (int k = 1; k <= bl_levels; ++k) {
      for (int i = 1; i <= n; ++i) {
        visc_m(i, k) = visc_m(i, k) * rneutml_sq(i, k);
        visc_h(i, k) = visc_h(i, k) * rneutml_sq(i, k);
      }
      if (k < bl_levels) {
        for (int i = 1; i <= n; ++i) {
          visc_h(i, k) = visc_h(i, k) * fh_3d(i, k + 1);
          visc_m(i, k) = visc_m(i, k) * fm_3d(i, k + 1);
          visc_h(i, k) = fmin2(visc_h(i, k), max_diff(i));
          visc_m(i, k) = fmin2(visc_m(i, k), max_diff(i));
        }
      }
    }
  }

  // Max height of BL turbulent mixing
  if (BL_diag.l_zht)
    for (int i = 1; i <= n; ++i) {
      BL_diag.zht(i) = fmax2(zhnl(i), zhsc(i));
      if (ntml(i) > ntml_nl(i)) BL_diag.zht(i) = fmax2(BL_diag.zht(i), zh_local(i));
    }

  for (int i = 1; i <= n; ++i) {
    zh(i) = zhnl(i);
    if (ntml(i) > ntml_nl(i)) {
      zh(i) = fmax2(zh(i), zh_local(i));
      // l_fix_zh true: no forced_cu override
    }
    bl_type_1(i) = zero;
    bl_type_2(i) = zero;
    bl_type_3(i) = zero;
    bl_type_4(i) = zero;
    bl_type_5(i) = zero;
    bl_type_6(i) = zero;
    bl_type_7(i) = zero;
  }

  for (int i = 1; i <= n; ++i) {
    if (dynamic_bl_diag(i)) {
      bl_type_7(i) = one;
    } else {
      if (!unstable(i) && !dsc(i) && !cumulus(i)) {
        bl_type_1(i) = one;
      } else if (!unstable(i) && dsc(i) && !cumulus(i)) {
        bl_type_2(i) = one;
      } else if (unstable(i) && !cumulus(i) && !dsc(i)) {
        if (ntml(i) > ntml_nl(i)) bl_type_7(i) = one;
        else bl_type_3(i) = one;
      } else if (unstable(i) && dsc(i) && !cumulus(i)) {
        bl_type_4(i) = one;
      } else if (dsc(i) && cumulus(i)) {
        bl_type_5(i) = one;
      } else if (!dsc(i) && cumulus(i)) {
        bl_type_6(i) = one;
        if (cumulus_cth(i) < shallow_cu_maxtop) bl_type_6(i) = 2.0;
      }
    }
  }

  ex_flux_tq(n, bl_levels, BL_diag, tl, qw, rdz_charney_grid, rhokh, rhokhz, grad_t_adj, grad_q_adj, rhof2, rhofsc,
             ft_nt, fq_nt, ft_nt_dscb, fq_nt_dscb, tothf_zh, tothf_zhsc, totqf_zh, totqf_zhsc, weight_1dbl_rho, ntml_nl,
             ntdsc, nbdsc, ftl, fqw);

  for (int k = 2; k <= bl_levels; ++k)
    for (int i = 1; i <= n; ++i) f_ngstress(i, k) = weight_1dbl(i, k) * f_ngstress(i, k);

  for (int i = 1; i <= n; ++i) {
    uw0(i) = -rhokm(i, 1) * (u_p(i, 1) - u_0_px(i));
    vw0(i) = -rhokm(i, 1) * (v_p(i, 1) - v_0_px(i));
    if (jules_surface_mod::formdrag == jules_surface_mod::explicit_stress) {
      uw0(i) = uw0(i) - tau_fd_x(i, 1);
      vw0(i) = vw0(i) - tau_fd_y(i, 1);
    }
  }

  for (int i = 1; i <= n; ++i) {
    if (non_local_bl != on) {
      ntml(i) = ntml_local(i);
    } else if (cumulus(i)) {
      if (!cv_run_mod::l_param_conv) ntml(i) = 2 > ntml_nl(i) - 1 ? 2 : ntml_nl(i) - 1;
    } else {
      ntml(i) = ntml_nl(i) > ntdsc(i) ? ntml_nl(i) : ntdsc(i);
    }
  }

  for (int i = 1; i <= n; ++i) {
    wstar(i) = zero;
    wthvs(i) = zero;
    cu_over_orog(i) = zero;
    if (cumulus(i)) {
      if (fb_surf(i) > zero) {
        wstar(i) = frpow(zh(i) * fb_surf(i), one_third);
        wthvs(i) = fb_surf(i) / (g * bt(i, 1));
      }
      wstar(i) = fmax2(0.1, wstar(i));
    }
    if (uw0(i) >= 5.0) uw0(i) = 5.0;
    else if (uw0(i) <= -5.0) uw0(i) = -5.0;
    if (vw0(i) >= 5.0) vw0(i) = 5.0;
    else if (vw0(i) <= -5.0) vw0(i) = -5.0;
  }

  if (cv_run_mod::l_param_conv) {
    for (int l = 1; l <= land_pts; ++l) {
      const int il = land_index(l);
      if (cumulus(il) && ho2r2_orog(l) > 900.0) {
        cumulus(il) = 0;
        l_shallow(il) = 0;
        bl_type_5(il) = zero;
        bl_type_6(il) = zero;
        cu_over_orog(il) = one;
        if (ntml(il) >= 3) ntml(il) = ntml(il) - 2;
      }
    }
    for (int i = 1; i <= n; ++i) {
      if (!cumulus(i)) l_shallow(i) = 0;
      if (cumulus(i)) ntml(i) = ntml_save(i);
    }
  }

  for (int i = 1; i <= n; ++i) {
    if (cumulus(i) && l_shallow(i)) shallowc(i) = one;
    else shallowc(i) = zero;
  }

  // i_rhcpt == rhcpt_tke_based (the variance diagnostics l_slvar, l_qwvar, l_slqw are off)
  if (cloud_inputs_mod::i_rhcpt == cloud_inputs_mod::rhcpt_tke_based) {
  const double b2 = 15.0;
  const double root6 = std::sqrt(6.0);
  {
    const int k = 2;
    for (int i = 1; i <= n; ++i) qsat_wat_mix(&qsw_arr(i), &tl(i, k - 1), &p_theta_levels(i, k - 1), 1);
    for (int i = 1; i <= n; ++i) {
      double sl_var = zero, qw_var = zero, sl_qw = zero;
      if (BL_diag.tke(i, k) > small_tke) {
        const double weight1 = z_uv(i, k) - z_uv(i, k - 1);
        const double weight2 = z_tq(i, k - 1) - z_uv(i, k - 1);
        const double weight3 = z_uv(i, k) - z_tq(i, k - 1);
        const double var_fac = b2 * rhokm(i, k) / (weight1 * BL_diag.tke(i, k) * rho_wet_tq(i, k - 1) * rho_mix_tq(i, k - 1));
        qw_var = std::fabs(-var_fac * (weight2 * fqw(i, k) * dqwdz(i, k) + weight3 * fqw(i, k - 1) * dqwdz(i, k - 1)));
        sl_var = std::fabs(-var_fac * (weight2 * ftl(i, k) * dsldz(i, k) + weight3 * ftl(i, k - 1) * dsldz(i, k - 1)));
        sl_qw = -one_half * var_fac *
                (weight2 * (ftl(i, k) * dqwdz(i, k) + fqw(i, k) * dsldz(i, k)) +
                 weight3 * (ftl(i, k - 1) * dqwdz(i, k - 1) + fqw(i, k - 1) * dsldz(i, k - 1)));
      }
      const double exner = frpow(p_theta_levels(i, k - 1) / pref, kappa);
      sgm(i) = fipow(a_dqsdt(i, k - 1), 2) * fipow(exner, 2) * sl_var + fipow(a_qs(i, k - 1), 2) * qw_var -
               2.0 * a_qs(i, k - 1) * a_dqsdt(i, k - 1) * exner * sl_qw;
      sgm(i) = std::sqrt(fmax2(sgm(i), zero));
    }
    for (int i = 1; i <= n; ++i) {
      const double delta_x = std::sqrt(r_theta_levels(i, k - 1) * cderived_mod::delta_lambda * r_theta_levels(i, k - 1) *
                                       cderived_mod::delta_phi);
      max_rhcpt(i) = fmin2(0.99, 0.997 - 0.0078 * std::log(0.001 * delta_x));
      min_rhcpt(i) = fmax2(0.6, 0.846 - 0.065 * std::log(0.001 * delta_x));
      rhcpt(i, k - 1) = fmin2(max_rhcpt(i), fmax2(min_rhcpt(i), one - root6 * sgm(i) / (a_qs(i, k - 1) * qsw_arr(i))));
    }
  }
  for (int k = 3; k <= bl_levels - 1; ++k) {
    for (int i = 1; i <= n; ++i) qsat_wat_mix(&qsw_arr(i), &tl(i, k - 1), &p_theta_levels(i, k - 1), 1);
    for (int i = 1; i <= n; ++i) {
      double sl_var = zero, qw_var = zero, sl_qw = zero;
      if (BL_diag.tke(i, k) > small_tke) {
        const double weight1 = z_uv(i, k) - z_uv(i, k - 1);
        const double weight2 = z_tq(i, k - 1) - z_uv(i, k - 1);
        const double weight3 = z_uv(i, k) - z_tq(i, k - 1);
        const double var_fac = b2 * rhokm(i, k) / (weight1 * BL_diag.tke(i, k) * rho_wet_tq(i, k - 1) * rho_mix_tq(i, k - 1));
        int kp = k;
        int km = k - 1;
        if ((kp == ntml(i) && sml_disc_inv(i) == 2) || (kp == ntdsc(i) && dsc_disc_inv(i) == 2)) kp = km;
        if ((km == ntml(i) && sml_disc_inv(i) == 2) || (km == ntdsc(i) && dsc_disc_inv(i) == 2)) km = kp;
        qw_var = std::fabs(-var_fac * (weight2 * fqw(i, kp) * dqwdz(i, kp) + weight3 * fqw(i, km) * dqwdz(i, km)));
        sl_var = std::fabs(-var_fac * (weight2 * ftl(i, kp) * dsldz(i, kp) + weight3 * ftl(i, km) * dsldz(i, km)));
        sl_qw = -one_half * var_fac *
                (weight2 * (ftl(i, k) * dqwdz(i, k) + fqw(i, k) * dsldz(i, k)) +
                 weight3 * (ftl(i, k - 1) * dqwdz(i, k - 1) + fqw(i, k - 1) * dsldz(i, k - 1)));
      }
      const double exner = frpow(p_theta_levels(i, k - 1) / pref, kappa);
      sgm(i) = fipow(a_dqsdt(i, k - 1), 2) * fipow(exner, 2) * sl_var + fipow(a_qs(i, k - 1), 2) * qw_var -
               2.0 * a_qs(i, k - 1) * a_dqsdt(i, k - 1) * exner * sl_qw;
    }
    for (int i = 1; i <= n; ++i) {
      sgm(i) = std::sqrt(fmax2(sgm(i), zero));
      rhcpt(i, k - 1) = fmin2(max_rhcpt(i), fmax2(min_rhcpt(i), one - root6 * sgm(i) / (a_qs(i, k - 1) * qsw_arr(i))));
    }
  }
  for (int k = bl_levels - 1; k <= k_end; ++k)
    for (int i = 1; i <= n; ++i) rhcpt(i, k) = 0.8;
  }  // i_rhcpt

  // PC2 with bimodal initiation
  if (cloud_inputs_mod::i_cld_vn == 3 ||
      (cloud_inputs_mod::i_cld_vn == cloud_inputs_mod::i_cld_pc2 && cloud_inputs_mod::i_pc2_init_method == 2)) {
    constexpr double bm_negative_init = -999.0;
    for (int k = 1; k <= k_end; ++k)
      for (int i = 1; i <= n; ++i) tgrad_bm(i, k) = bm_negative_init;
    for (int k = 2; k <= bl_levels - 1; ++k)
      for (int i = 1; i <= n; ++i) {
        if (k - 1 > kplume(i) && k > 2 && z_tq(i, k - 1) > one_half * zhnl(i) &&
            (cloud_inputs_mod::i_bm_ez_opt == cloud_inputs_mod::i_bm_ez_subcrit || (z_tq(i, k - 1) < 3.0e3) ||
             ((z_tq(i, k - 1) - zh(i)) < cloud_inputs_mod::ez_max_bm) ||
             ((z_tq(i, k - 1) - zhsc(i)) < cloud_inputs_mod::ez_max_bm)))
          tgrad_bm(i, k - 1) = dsldzm(i, k);
      }
  }
  (void)bt_gb;
}

}  // namespace lfric::physics
