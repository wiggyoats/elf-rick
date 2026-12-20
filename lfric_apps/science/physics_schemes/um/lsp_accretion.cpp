// lsp_accretion (UM large_scale_precipitation/lsp_accretion.f90).
// Ported: l_warm_new with l_inhomog (the LFRic settings), with the prognostic precipitation
// fraction (l_mcr_precfrac), without water tracers.
#include "support/scratch_alloc.hpp"
#include "science/physics_schemes/um/lsp_accretion.hpp"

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

// lsp_accretion
void lsp_accretion(int points, float timestep, const float* qgraup, float* qcl, float* qrain, const float* cfliq,
                   const float* rainfrac, const float* rain_liq, const float* rain_mix, const float* /*rho*/,
                   const float* /*corr*/, const float* /*dhir*/, const float* rain_nofall, float* ptransfer,
                   float one_over_tsi, const float* r_theta_levels_c, const float* fv_cos_theta_latitude_c,
                   const float* f_arr1, const float* f_arr2, const float* f_arr3, bool l_update_dqprec,
                   float* dqprec_liq, float* dqprec_mix, float* precfrac_k) {
  using mphys_inputs_mod::l_warm_new;
  using mphys_inputs_mod::l_mcr_precfrac;
  using mphys_inputs_mod::l_fsd_generator;
  using mphys_inputs_mod::c_r_correl;
  if (!l_warm_new) throw std::runtime_error("lsp_accretion: .not. l_warm_new not ported");
  if (!mphys_constants_mod::l_inhomog) throw std::runtime_error("lsp_accretion: .not. l_inhomog not ported");
  using mphys_inputs_mod::i_homog_areas;
  using mphys_inputs_mod::i_sg_correl;
  using mphys_inputs_mod::i_update_precfrac;
  using mphys_inputs_mod::l_subgrid_graupel_frac;
  if (!l_fsd_generator) throw std::runtime_error("lsp_accretion: .not. l_fsd_generator not ported");
  // i_fsd is never set by LFRic (imdi), so it never equals ip_fsd_constant (0)
  svec<float> dpr(points), fsd_qc(points), fsd_qr(points);
  svec<int> ix(points + 1);
  float x_in_km, bias;
  int npts = 0;

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    if (rainfrac[j] > zero && qrain[j] > zero && cfliq[j] > zero) {
      npts = npts + 1;
      ix[npts] = i;
    } else {
      dpr[j] = zero;
    }
  }

  for (int c = 1; c <= npts; ++c) {
    const int i = ix[c];
    const int j = i - 1;
    x_in_km = 0.001f * std::sqrt(r_theta_levels_c[j] * fsd_eff_lam * r_theta_levels_c[j] * fsd_eff_phi *
                                 fv_cos_theta_latitude_c[j]);
    if (cfliq[j] < one) {
      fsd_qc[j] = (f_arr2[j] - f_arr3[j] * cfliq[j]) *
                  (frpow(x_in_km * cfliq[j], 0.333f) *
                   frpow(frpow(f_cons[1] * x_in_km * cfliq[j], f_cons[2]) + one, f_cons[3]));
    } else {
      fsd_qc[j] = f_arr1[j] * (frpow(x_in_km, 0.333f) * frpow(frpow(f_cons[1] * x_in_km, f_cons[2]) + one, f_cons[3]));
    }
    fsd_qr[j] = (1.1f - 0.8f * rainfrac[j]) *
                (frpow(x_in_km * rainfrac[j], 0.333f) *
                 frpow(frpow(0.11f * x_in_km * rainfrac[j], 1.14f) + one, -0.22f));
    fsd_qc[j] = fsd_qc[j] * two_d_fsd_factor;
    fsd_qr[j] = fsd_qr[j] * two_d_fsd_factor;
  }

  for (int c = 1; c <= npts; ++c) {
    const int i = ix[c];
    const int j = i - 1;
    const float a = one + fipow(fsd_qc[j], 2);
    const float b = one + fipow(fsd_qr[j], 2);
    bias = (frpow(a, -half * acc_qc) * frpow(a, half * fipow(acc_qc, 2)) * frpow(b, -half * acc_qr) *
            frpow(b, half * fipow(acc_qr, 2))) *
           std::exp(c_r_correl * acc_qc * acc_qr * std::sqrt(std::log(a) * std::log(b)));
    dpr[j] = acc_pref * bias * frpow(qcl[j] / cfliq[j], acc_qc) *
             frpow(qrain[j] * rain_nofall[j] / rainfrac[j], acc_qr) * timestep * (rain_liq[j] + rain_mix[j]);
    dpr[j] = fmax2(fmin2(dpr[j], qcl[j] * (rain_liq[j] + rain_mix[j]) / cfliq[j] - qcfmin), zero);
    ptransfer[j] = ptransfer[j] + dpr[j] * one_over_tsi;
    qrain[j] = qrain[j] + dpr[j];
    qcl[j] = qcl[j] - dpr[j];
  }

  if (l_mcr_precfrac && l_update_dqprec) {
    if (i_update_precfrac == i_homog_areas) {
      for (int c = 1; c <= npts; ++c) {
        const int j = ix[c] - 1;
        const float frac = rain_liq[j] / fmax2(rain_liq[j] + rain_mix[j], small_number);
        dqprec_liq[j] = dqprec_liq[j] + frac * dpr[j];
        dqprec_mix[j] = dqprec_mix[j] + (one - frac) * dpr[j];
      }
    } else if (i_update_precfrac == i_sg_correl) {
      svec<float> qprec(points), area_inc(points);
      for (int i = 1; i <= points; ++i) {
        const int j = i - 1;
        qprec[j] = fmax2(qrain[j] - dpr[j], zero);
        dpr[j] = fmax2(qrain[j], zero) - qprec[j];
        area_inc[j] = rain_liq[j] + rain_mix[j];
      }
      if (l_subgrid_graupel_frac) {
        for (int i = 1; i <= points; ++i) qprec[i - 1] = qprec[i - 1] + fmax2(qgraup[i - 1], zero);
      }
      lsp_combine_precfrac(points, qprec.data(), dpr.data(), precfrac_k, area_inc.data());
    }
  }
}

}  // namespace lfric::physics
