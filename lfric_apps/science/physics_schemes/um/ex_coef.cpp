// ex_coef (UM boundary_layer/ex_coef.f90), ported for the lfric_atm BOMEX
// configuration (Kprof, no stochastic physics, no Smagorinsky blending).
#include "science/physics_schemes/um/ex_coef.hpp"

#include <cfloat>
#include <cmath>
#include <stdexcept>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/conversions_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "jules/host/stochastic_physics_run_mod.hpp"
#include "science/physics_schemes/um/modules/turb_diff_mod.hpp"

namespace lfric::physics {

void ex_coef(int n, int bl_levels, int k_log_layr, BLDiag& BL_diag, V1<double> sigma_h, V1<double> flandg,
             V2<double> dvdzm, V2<double> ri, V2<double> rho_wet_tq, V2<double> z_uv, V2<double> z_tq, V1<double> z0m,
             V1<double> zhnl, V1<double> zhpar, V1<double> zhsc, V1<double> zdsc_base, V1<int> ntpar, V1<int> ntml_nl,
             V1<int> ntdsc, V1<int> nbdsc, V1<double> cumulus_cth, V2<double> rmlmax2, V2<double> rneutml_sq,
             V1<double> delta_smag, V1<int> cumulus, V2<double> weight_1dbl, double& lambda_min, V1<double> zh_local,
             V1<int> ntml_local, V2<double> elm, V2<double> elh, V2<double> elh_rho, V2<double> rhokm, V2<double> rhokh,
             V2<double> fm_3d, V2<double> fh_3d, V2<double> tke_loc) {
  using namespace bl_option_mod;
  (void)zhsc; (void)zdsc_base;
  constexpr double vkman = 0.4;
  constexpr double eh = 25.0, em = 4.0, r_c_tke = one / 0.41;
  constexpr double subbmin = 1.43, subcmin = 1.43, subbmax = 40.0, subcmax = 16.0;
  (void)k_log_layr;

  if (local_fa != to_sharp_across_1km && local_fa != free_trop_layers && local_fa != smooth_to_bdys)
    throw std::runtime_error("ex_coef: local_fa not ported");
  if (sg_orog_mixing != off && sg_orog_mixing != sg_shear && sg_orog_mixing != sg_shear_enh_lambda)
    throw std::runtime_error("ex_coef: sg_orog_mixing extended_tail not ported");
  if (sbl_op != sharp_sea_mes_land && sbl_op != sharpest) throw std::runtime_error("ex_coef: sbl_op not ported");
  if (cbl_op != lem_conven) throw std::runtime_error("ex_coef: cbl_op not ported");
  if (Variable_RiC != on) throw std::runtime_error("ex_coef: Variable_RiC off not ported");

  A1<double> func(1, n), prandtl_number(1, n), ricrit(1, n), weight_bltop(1, n), sharp(1, n);
  A1<int> topbl(1, n);
  A2<double> turb_length(1, n, 2, bl_levels + 1), BL_weight(1, n, 1, bl_levels);

  namespace rp = stochastic_physics_run_mod;
  double g0, a_ri, b_ri;
  if (rp::l_rp2) {
    // (ritrans is the module's: it keeps 1/g0 for the rest of the run)
    g0 = rp::g0_rp[rp::rp_idx - 1];
    ritrans = one / g0;
    a_ri = zero;
    b_ri = 2.0 * g0;
  } else {
    g0 = 10.0;
    a_ri = (one - g0 * ritrans) / frpow(one - g0 * ritrans / 2.0, 2.0);
    b_ri = (g0 / 2.0) / frpow(one - g0 * ritrans / 2.0, 2.0);
  }
  const double dh = g0 / eh;
  const double dm = g0 / em;
  (void)dh; (void)dm;

  double pr_n = one;
  if (Prandtl == LockMailhot2004) pr_n = 0.7;
  if (sbl_op == lem_stability || cbl_op == lem_std || cbl_op == lem_conven || cbl_op == lem_adjust) pr_n = 0.7;
  const double r_pr_n = one / pr_n;

  lambda_min = rp::l_rp2 ? rp::lambda_min_rp[rp::rp_idx - 1] : lambda_min_nml;

  // cbl_op == lem_conven, or between the conventional and standard models with random parameters (RP2b)
  double subb = 1.43, subc = 1.43;
  if (rp::l_rp2 && rp::i_rp_scheme == rp::i_rp2b) {
    subb = subbmin + (subbmax - subbmin) * rp::cbl_mix_fac_rp[rp::rp_idx - 1];
    subc = subcmin + (subcmax - subcmin) * rp::cbl_mix_fac_rp[rp::rp_idx - 1];
  }
  const double rlambda_fac = one / lambda_fac;

  for (int i = 1; i <= n; ++i) {
    topbl(i) = 0;
    prandtl_number(i) = pr_n;
    weight_bltop(i) = one;
  }
  for (int i = 1; i <= n; ++i) ricrit(i) = rp::l_rp2 ? rp::ricrit_rp[rp::rp_idx - 1] : one;

  // Initialise 3D stability functions
  if (turb_diff_mod::l_subfilter_vert || turb_diff_mod::l_subfilter_horiz)
    for (int k = 1; k <= bl_levels; ++k)
      for (int i = 1; i <= n; ++i) {
        fm_3d(i, k) = zero;
        fh_3d(i, k) = zero;
      }

  // Variable_RiC == on
  if (sbl_op == sharpest) {
    for (int i = 1; i <= n; ++i) ricrit(i) = RiCrit_sharp;
  } else {  // sharp_sea_mes_land
    for (int i = 1; i <= n; ++i) {
      if (flandg(i) < one_half) ricrit(i) = RiCrit_sharp;
      else ricrit(i) = rp::l_rp2 ? rp::ricrit_rp[rp::rp_idx - 1] : one;
    }
  }

  for (int k = 2; k <= bl_levels; ++k) {
    for (int i = 1; i <= n; ++i) {
      if (!topbl(i) && (ri(i, k) > ricrit(i) || k == bl_levels)) {
        topbl(i) = 1;
        if (local_fa >= ntml_level_corrn) ntml_local(i) = (k - 2 > 1) ? k - 2 : 1;
        else ntml_local(i) = k - 1;
        zh_local(i) = z_uv(i, ntml_local(i) + 1);
      }
    }
  }

  for (int i = 1; i <= n; ++i)
    if (ishear_bl == 1 && ntml_local(i) > ntpar(i)) cumulus(i) = 0;

  if (local_fa == smooth_to_bdys) {
    // turb_length from sub-critical layer depths, with interpolation and tapering
    for (int k = 2; k <= bl_levels + 1; ++k)
      for (int i = 1; i <= n; ++i) turb_length(i, k) = zero;
    for (int i = 1; i <= n; ++i) {
      int kb = 0, kt = 0;
      double zbot = uninit_value<double>(), ztop = uninit_value<double>(), interp;
      for (int k = 2; k <= bl_levels - 1; ++k) {
        if (k == 2 && ri(i, k) <= ricrit(i)) {
          zbot = zero;
          kb = k;
        }
        if (ri(i, k) > ricrit(i) && ri(i, k + 1) <= ricrit(i)) {
          interp = (ri(i, k) - ricrit(i)) / (ri(i, k) - ri(i, k + 1));
          interp = fmax2(zero, fmin2(one, interp));
          zbot = (one - interp) * z_tq(i, k - 1) + interp * z_tq(i, k);
          kb = k + 1;
        }
        if (ri(i, k) <= ricrit(i) && ri(i, k + 1) > ricrit(i)) {
          interp = (ri(i, k) - ricrit(i)) / (ri(i, k) - ri(i, k + 1));
          interp = fmax2(zero, fmin2(one, interp));
          ztop = (one - interp) * z_tq(i, k - 1) + interp * z_tq(i, k);
          kt = k;
        }
        if (k == bl_levels - 1 && ri(i, k + 1) <= ricrit(i)) {
          ztop = z_uv(i, k + 1);
          kt = k + 1;
        }
        if (kb > 0 && kt > 0) {
          for (int kl = kb; kl <= kt; ++kl)
            turb_length(i, kl) = (z_tq(i, kl - 1) - zbot) * (ztop - z_tq(i, kl - 1)) * 4.0 / (ztop - zbot);
          if (kb == 2) {
            zh_local(i) = ztop;
            for (int kl = kb; kl <= kt; ++kl)
              if (z_tq(i, kl - 1) < one_half * ztop) turb_length(i, kl) = ztop;
          }
          kb = 0;
          kt = 0;
        }
      }
      if (zhnl(i) > zh_local(i)) {
        ztop = zhnl(i);
        for (int kl = 2; kl <= ntml_nl(i) + 2; ++kl) {
          if (z_tq(i, kl - 1) < one_half * ztop) turb_length(i, kl) = ztop;
          else if (z_tq(i, kl - 1) < ztop) turb_length(i, kl) = (z_tq(i, kl - 1)) * (ztop - z_tq(i, kl - 1)) * 4.0 / ztop;
        }
      }
      if (ntdsc(i) > 0) {
        zbot = zdsc_base(i);
        ztop = zhsc(i);
        for (int kl = nbdsc(i); kl <= ntdsc(i) + 2; ++kl)
          turb_length(i, kl) = fmax2(turb_length(i, kl), (z_tq(i, kl - 1) - zbot) * (ztop - z_tq(i, kl - 1)) * 4.0 / (ztop - zbot));
      }
    }
  } else {
    for (int k = 2; k <= bl_levels; ++k)
      for (int i = 1; i <= n; ++i) turb_length(i, k) = lambda_min * rlambda_fac;
    if (blending_option == blend_cth_shcu_only)
      // the Smagorinsky mixing length as the background length where it is the smaller
      for (int k = 2; k <= bl_levels; ++k)
        for (int i = 1; i <= n; ++i) turb_length(i, k) = fmin2(turb_length(i, k), std::sqrt(rmlmax2(i, k)));
  }
  if (local_fa != smooth_to_bdys)
  if (local_fa == free_trop_layers) {
    for (int i = 1; i <= n; ++i) {
      bool subcrit = false;
      int kb = 0, kt = 0;
      for (int k = 3; k <= bl_levels; ++k) {
        if (k > ntml_local(i) + 1 && ri(i, k) < ricrit(i) && !subcrit) {
          kb = k;
          subcrit = true;
        }
        if (ri(i, k) >= ricrit(i) && subcrit) {
          kt = k - 1;
          subcrit = false;
          const double turb_length_layer = z_uv(i, kt) - z_uv(i, kb - 1);
          for (int kl = kb; kl <= kt; ++kl)
            turb_length(i, kl) = fmax2(turb_length(i, kl), fmin2(turb_length_layer, lambda_max_nml * rlambda_fac));
        }
      }
    }
  }
  if (local_fa != smooth_to_bdys && blending_option != off) {
    // the turbulence length the blending sees: at least the depth of the mixed and decoupled layers
    for (int k = 2; k <= bl_levels; ++k)
      for (int i = 1; i <= n; ++i) {
        if (k - 1 <= std::max(ntml_nl(i), ntml_local(i)))
          turb_length(i, k) = fmax2(turb_length(i, k), fmax2(z_uv(i, ntml_nl(i) + 1), zh_local(i)));
        if (k - 1 >= nbdsc(i) && k - 1 <= ntdsc(i))
          turb_length(i, k) = fmax2(turb_length(i, k), z_uv(i, ntdsc(i) + 1) - z_uv(i, nbdsc(i)));
      }
  }

  const double lambda_min_use = local_fa == smooth_to_bdys ? 0.0 : lambda_min;
  for (int k = 2; k <= bl_levels; ++k) {
    for (int i = 1; i <= n; ++i) {
      double z_scale;
      if (local_fa == smooth_to_bdys) z_scale = turb_length(i, k);
      else z_scale = zh_local(i);
      double lambdam = fmax2(lambda_min_use, (rp::l_rp2 ? rp::par_mezcla_rp[rp::rp_idx - 1] : lambda_fac) * z_scale);
      if (k >= ntml_local(i) + 2) lambdam = lambda_min_use;
      if (local_fa == free_trop_layers || local_fa == smooth_to_bdys) lambdam = fmax2(lambdam, lambda_fac * turb_length(i, k));
      if (local_fa == smooth_to_bdys) lambdam = fmax2(fmin2(lambdam, lambda_max_nml), lambda_min);
      const double lambdah = lambdam;
      if (k <= k_log_layr) {
        double vkz = vkman * (z_uv(i, k) - z_uv(i, k - 1));
        double f_log = std::log((z_uv(i, k) + z0m(i)) / (z_uv(i, k - 1) + z0m(i)));
        elm(i, k) = vkz / (f_log + vkz / lambdam);
        elh(i, k) = vkz / (f_log + vkz / lambdah);
        vkz = vkman * (z_tq(i, k) - z_tq(i, k - 1));
        f_log = std::log((z_tq(i, k) + z0m(i)) / (z_tq(i, k - 1) + z0m(i)));
        elh_rho(i, k) = vkz / (f_log + vkz / lambdah);
      } else {
        double vkz = vkman * (z_tq(i, k - 1) + z0m(i));
        elm(i, k) = vkz / (one + vkz / lambdam);
        elh(i, k) = vkz / (one + vkz / lambdah);
        vkz = vkman * (z_uv(i, k) + z0m(i));
        elh_rho(i, k) = vkz / (one + vkz / lambdah);
      }
    }
    if (blending_option != off) {
      // blending the 1D mixing lengths with the Smagorinsky one by the grid's size against the turbulence's
      constexpr double pi = conversions_mod::pi;
      for (int i = 1; i <= n; ++i) {
        const double zz = z_tq(i, k - 1);  // height of rhokm(k)
        double z_scale = fmax2(zz, turb_length(i, k));
        double zht = fmax2(z_uv(i, ntml_nl(i) + 1), zh_local(i));
        if (cumulus(i) && blending_option != blend_cth_shcu_only) {
          z_scale = fmax2(z_scale, zhpar(i));
          zht = fmax2(zht, zhpar(i));
        } else if (cumulus(i) && blending_option == blend_cth_shcu_only && cumulus_cth(i) < shallow_cu_maxtop) {
          z_scale = fmax2(z_scale, cumulus_cth(i));
          zht = fmax2(zht, cumulus_cth(i));
        }
        if (ntdsc(i) > 0) zht = fmax2(zht, z_uv(i, ntdsc(i) + 1));
        if (k - 1 <= ntdsc(i)) z_scale = fmin2(z_scale, fmax2(turb_length(i, k), z_uv(i, ntdsc(i) + 1) - zz));
        if (blending_option == blend_except_cu && cumulus(i) && ntdsc(i) == 0) {
          weight_1dbl(i, k) = one;
        } else if (blending_option == blend_gridindep_fa || blending_option == blend_cth_shcu_only) {
          if (zz <= zht) {
            weight_1dbl(i, k) = one - std::tanh(beta_bl * z_scale / delta_smag(i)) *
                                          fmax2(zero, fmin2(one, (linear0 - delta_smag(i) / z_scale) * rlinfac));
            weight_bltop(i) = weight_1dbl(i, k);
          } else {  // above the boundary layer
            const double zfa = fmin2(2.0 * zht, zht + 1000.0);
            if (zz <= zfa)
              weight_1dbl(i, k) = one + one_half * (weight_bltop(i) - one) * (one + std::cos(pi * (zz - zht) / (zfa - zht)));
            else
              weight_1dbl(i, k) = one;
            if ((local_fa == free_trop_layers || local_fa == smooth_to_bdys) && ri(i, k) < ricrit(i)) {
              z_scale = turb_length(i, k);
              weight_1dbl(i, k) = one - std::tanh(beta_bl * z_scale / delta_smag(i)) *
                                            fmax2(zero, fmin2(one, (linear0 - delta_smag(i) / z_scale) * rlinfac));
            }
          }
        } else {
          const double zfa = zht + 1000.0;
          double beta;
          if (zz <= zht) beta = beta_bl;
          else if (zz <= zfa) beta = beta_bl * (zfa - zz) / (zfa - zht) + beta_fa * (zz - zht) / (zfa - zht);
          else beta = beta_fa;
          weight_1dbl(i, k) = one - std::tanh(beta * z_scale / delta_smag(i)) *
                                        fmax2(zero, fmin2(one, (linear0 - delta_smag(i) / z_scale) * rlinfac));
        }
        const double elm_1d = elm(i, k), elh_1d = elh(i, k);
        elm(i, k) = elm(i, k) * weight_1dbl(i, k) + std::sqrt(rneutml_sq(i, k - 1)) * (one - weight_1dbl(i, k));
        elh(i, k) = elh(i, k) * weight_1dbl(i, k) + std::sqrt(rneutml_sq(i, k - 1)) * (one - weight_1dbl(i, k));
        if (cap_blended_ml) {
          elm(i, k) = fmin2(elm_1d, elm(i, k));
          elh(i, k) = fmin2(elh_1d, elh(i, k));
        }
      }
    }
  }

  for (int k = 1; k <= bl_levels; ++k)
    for (int i = 1; i <= n; ++i) BL_weight(i, k) = one;

  if (local_fa == to_sharp_across_1km) {
    const double z_scale = 1000.0;
    for (int k = 2; k <= bl_levels; ++k)
      for (int i = 1; i <= n; ++i) {
        const double zpr = z_tq(i, k - 1) / z_scale;
        BL_weight(i, k) = one_half * (one - std::tanh(3.0 * (zpr - one)));
      }
  }

  if (sg_orog_mixing != off) {
    // subgrid orographic height dependence of the stability-function weight
    for (int k = 2; k <= bl_levels; ++k)
      for (int i = 1; i <= n; ++i)
        if (sigma_h(i) > one) {
          const double zpr = z_tq(i, k - 1) / sigma_h(i);
          BL_weight(i, k) = one_half * (one - std::tanh(4.0 * (zpr - one)));
        }
  }

  for (int k = 2; k <= bl_levels; ++k) {
    if (sbl_op == sharpest) {
      for (int i = 1; i <= n; ++i) {
        if (ri(i, k) < ritrans) func(i) = one - one_half * g0 * ri(i, k);
        else func(i) = one / (a_ri + b_ri * ri(i, k));
        func(i) = func(i) * func(i);
      }
    } else {  // sbl_op == sharp_sea_mes_land
    {
      const double z_scale = 200.0;
      for (int i = 1; i <= n; ++i) {
        double fm, fm_louis;
        if (ri(i, k) >= zero) {
          fm = one / (one + one_half * g0 * ri(i, k));
          fm_louis = fm * fm;
        } else {
          fm_louis = one;
        }
        if (ri(i, k) < ritrans) fm = one - one_half * g0 * ri(i, k);
        else fm = one / (a_ri + b_ri * ri(i, k));
        const double fm_sharpest = fm * fm;
        if (flandg(i) < one_half) {
          func(i) = fm_sharpest;
        } else {
          if (z_tq(i, k - 1) >= z_scale) func(i) = fm_sharpest;
          else func(i) = fm_louis * (one - z_tq(i, k - 1) / z_scale) + fm_sharpest * z_tq(i, k - 1) / z_scale;
        }
      }
    }

    }  // sbl_op

    if (local_fa == to_sharp_across_1km)
    for (int i = 1; i <= n; ++i) {
      if (ri(i, k) < ritrans) sharp(i) = one - one_half * g0 * ri(i, k);
      else sharp(i) = one / (a_ri + b_ri * ri(i, k));
      sharp(i) = sharp(i) * sharp(i);
      func(i) = func(i) * BL_weight(i, k) + sharp(i) * (one - BL_weight(i, k));
    }

    // Prandtl == LockMailhot2004 (sbl_op /= lem_stability)
    for (int i = 1; i <= n; ++i) prandtl_number(i) = fmin2(pr_max, pr_n * (one + 2.0 * ri(i, k)));

    for (int i = 1; i <= n; ++i) {
      if (BL_diag.l_elm3d) BL_diag.elm3d(i, k) = elm(i, k);
      double fm, fh;
      if (ri(i, k) >= zero) {
        fh = func(i) * r_pr_n;
        fm = fh * prandtl_number(i);
      } else {
        // cbl_op == lem_conven
        fm = std::sqrt(one - subc * ri(i, k));
        fh = std::sqrt(one - subb * ri(i, k)) * r_pr_n;
      }
      if (turb_diff_mod::l_subfilter_vert || turb_diff_mod::l_subfilter_horiz) {
        fm_3d(i, k) = fm;
        fh_3d(i, k) = fh;
      }
      rhokm(i, k) = rho_wet_tq(i, k - 1) * elm(i, k) * elm(i, k) * dvdzm(i, k) * fm;
      // l_mr_physics
      rhokh(i, k) = elm(i, k) * dvdzm(i, k) * fh;
      // the whole KH profile, including elh, is interpolated (bdy_expl2) under free_trop_layers
      if (local_fa == free_trop_layers || local_fa == smooth_to_bdys) rhokh(i, k) = rhokh(i, k) * elh(i, k);
      if (BL_diag.l_tke) {
        const double rpr = fh / fmax2(fm, DBL_MIN);
        double rifac;
        if (improved_tke_diag) rifac = fmax2(one_half, one - ri(i, k) * rpr);
        else rifac = fmax2(one_half, fmin2(10.0, one - ri(i, k) * rpr));
        tke_loc(i, k) = frpow(r_c_tke * elm(i, k) * dvdzm(i, k) * dvdzm(i, k) * (rhokm(i, k) / rho_wet_tq(i, k - 1)) * rifac,
                              two_thirds);
      }
    }
  }
}

}  // namespace lfric::physics
