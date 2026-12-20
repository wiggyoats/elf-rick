// lsp_autoc (UM large_scale_precipitation/lsp_autoc.f90).
// Ported: l_warm_new with l_inhomog (the LFRic settings), with the prognostic precipitation
// fraction (l_mcr_precfrac), without the autoconversion debiasing (l_auto_debias) and water tracers.
#include "support/scratch_alloc.hpp"
#include "science/physics_schemes/um/lsp_autoc.hpp"

#include <cmath>
#include <stdexcept>
#include <vector>

#include "support/fortran32.hpp"
#include "science/physics_schemes/um/lsp_combine_precfrac.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_constants_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

// lsp_autoc
void lsp_autoc(int points, float timestep, const float* qgraup, float* qcl, float* qrain, const float* /*t*/,
               const float* /*p*/, const float* cfliq, const float* /*rhcpt*/, const float* area_liq,
               const float* area_mix, const float* area_ice, float* rainfrac, float* rain_liq, float* rain_mix,
               float* rain_ice, float* rain_clear, float* rain_new, const float* /*rho*/, const float* /*rhor*/,
               const float* /*corr2*/, float /*lcrcp*/, float one_over_tsi, float* ptransfer, float* rftransfer,
               const float* n_drop_tpr, float* n_drop_out, const float* r_theta_levels_c,
               const float* fv_cos_theta_latitude_c, const float* f_arr1, const float* f_arr2,
               const float* f_arr3, float* dqprec_liq, float* dqprec_mix, float* dqprec_new,
               float* precfrac_k) {
  using mphys_inputs_mod::l_warm_new;
  using mphys_inputs_mod::l_mcr_precfrac;
  using mphys_inputs_mod::l_auto_debias;
  using mphys_inputs_mod::l_fsd_generator;
  if (!l_warm_new) throw std::runtime_error("lsp_autoc: .not. l_warm_new not ported");
  if (!mphys_constants_mod::l_inhomog) throw std::runtime_error("lsp_autoc: .not. l_inhomog not ported");
  using mphys_inputs_mod::i_homog_areas;
  using mphys_inputs_mod::i_sg_correl;
  using mphys_inputs_mod::i_update_precfrac;
  using mphys_inputs_mod::l_subgrid_graupel_frac;
  if (l_auto_debias) throw std::runtime_error("lsp_autoc: l_auto_debias not ported");
  if (!l_fsd_generator) throw std::runtime_error("lsp_autoc: .not. l_fsd_generator not ported");
  // i_fsd is never set by LFRic (imdi), so it never equals ip_fsd_constant (0)

  svec<float> n_drop(points + 1), dpr(points), autorate(points), fsd(points), bias(points);
  svec<int> ix(points + 1);
  float x_in_km, rainfracnew;
  int npts = 0;

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    if (qcl[j] > zero && cfliq[j] > zero) {
      npts = npts + 1;
      ix[npts] = i;
      n_drop[npts] = n_drop_tpr[j];
      n_drop_out[j] = n_drop[npts];
    } else {
      n_drop_out[j] = zero;
      dpr[j] = zero;
    }
  }

  for (int kk = 1; kk <= npts; ++kk) {
    const int j = ix[kk] - 1;
    autorate[j] = aut_pref * frpow(qcl[j] / cfliq[j], aut_qc) * frpow(1.0e-6f * n_drop[kk], aut_nc);
  }

  for (int kk = 1; kk <= npts; ++kk) {
    const int j = ix[kk] - 1;
    x_in_km = 0.001f * std::sqrt(r_theta_levels_c[j] * fsd_eff_lam * r_theta_levels_c[j] * fsd_eff_phi *
                                 fv_cos_theta_latitude_c[j]);
    if (cfliq[j] < one) {
      fsd[j] = (f_arr2[j] - f_arr3[j] * cfliq[j]) *
               (frpow(x_in_km * cfliq[j], 0.333f) *
                frpow(frpow(f_cons[1] * x_in_km * cfliq[j], f_cons[2]) + one, f_cons[3]));
    } else {
      fsd[j] = f_arr1[j] * (frpow(x_in_km, 0.333f) * frpow(frpow(f_cons[1] * x_in_km, f_cons[2]) + one, f_cons[3]));
    }
    fsd[j] = fsd[j] * two_d_fsd_factor;
  }

  for (int kk = 1; kk <= npts; ++kk) {
    const int i = ix[kk];
    const int j = i - 1;
    const float a = one + fipow(fsd[j], 2);
    bias[j] = frpow(a, -half * aut_qc) * frpow(a, half * fipow(aut_qc, 2));
    dpr[j] = autorate[j] * bias[j] * timestep * cfliq[j];
    dpr[j] = fmax2(fmin2(dpr[j], qcl[j] - qcfmin), zero);
    qcl[j] = qcl[j] - dpr[j];
    qrain[j] = qrain[j] + dpr[j];
    ptransfer[j] = ptransfer[j] + dpr[j] * one_over_tsi;

    if (dpr[j] > zero && !l_mcr_precfrac) {
      rainfracnew = fmax2(rainfrac[j], cfliq[j]);
      rftransfer[j] = rftransfer[j] + (rainfracnew - rainfrac[j]) * one_over_tsi;
      rainfrac[j] = rainfracnew;
      rain_liq[j] = fmin2(area_liq[j], rainfrac[j]);
      rain_mix[j] = fmin2(area_mix[j], rainfrac[j] - rain_liq[j]);
      rain_ice[j] = fmin2(area_ice[j], rainfrac[j] - rain_liq[j] - rain_mix[j]);
      rain_clear[j] = rainfrac[j] - rain_liq[j] - rain_mix[j] - rain_ice[j];
    }
  }

  if (l_mcr_precfrac) {
    if (i_update_precfrac == i_homog_areas) {
      for (int kk = 1; kk <= npts; ++kk) {
        const int j = ix[kk] - 1;
        const float area_new = fmax2(zero, area_liq[j] - rain_liq[j]) + fmax2(zero, area_mix[j] - rain_mix[j]);
        const float tmp = one / fmax2(rain_liq[j] + rain_mix[j] + area_new, small_number);
        dqprec_liq[j] = dqprec_liq[j] + dpr[j] * rain_liq[j] * tmp;
        dqprec_mix[j] = dqprec_mix[j] + dpr[j] * rain_mix[j] * tmp;
        dqprec_new[j] = dqprec_new[j] + dpr[j] * area_new * tmp;
        rain_new[j] = fmax2(rain_new[j], area_new);
      }
    } else if (i_update_precfrac == i_sg_correl) {
      svec<float> qprec(points), area_inc(points);
      for (int i = 1; i <= points; ++i) {
        const int j = i - 1;
        qprec[j] = fmax2(qrain[j] - dpr[j], zero);
        dpr[j] = fmax2(qrain[j], zero) - qprec[j];
        area_inc[j] = area_liq[j] + area_mix[j];
      }
      if (l_subgrid_graupel_frac) {
        for (int i = 1; i <= points; ++i) qprec[i - 1] = qprec[i - 1] + fmax2(qgraup[i - 1], zero);
      }
      lsp_combine_precfrac(points, qprec.data(), dpr.data(), precfrac_k, area_inc.data());
    }
  }
}

}  // namespace lfric::physics
