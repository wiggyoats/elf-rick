// lsp_melting (UM large_scale_precipitation/lsp_melting.f90).
// Water tracers (l_wtrac) are not ported.
#include "support/scratch_alloc.hpp"
#include "science/physics_schemes/um/lsp_melting.hpp"

#include <stdexcept>
#include <vector>

#include "support/fortran32.hpp"
#include "science/physics_schemes/um/lsp_combine_precfrac.hpp"
#include "science/physics_schemes/um/lsp_moments.hpp"
#include "science/physics_schemes/um/modules/free_tracers_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

// lsp_melting
void lsp_melting(int points, float timestep, const float* q, const float* q_ice, const float* qgraup, float* qcf,
                 const float* qcft, float* qrain, const float* qsl, float* t, const float* p, const float* area_liq,
                 const float* area_mix, const float* area_ice, const float* area_clear, const float* cficei,
                 const float* frac_ice_above, float* rainfrac, float* rain_liq, float* rain_mix, float* rain_ice,
                 float* rain_clear, float* rain_new, float* cf, float* cff, const float* rho, const float* rhor,
                 float m0_, const float* tcg, const float* tcgi, const float* corr2, const float* rocor,
                 const float* ice_nofall, float lfrcp_, int ice_type, bool l_psd, float* ptransfer,
                 float one_over_tsi, float* cftransfer, float* cfftransfer, float* rftransfer,
                 const bool* l_use_agg_vt, float* dqprec_ice, float* dqprec_mix, float* dqprec_new,
                 float* precfrac_k) {
  using mphys_inputs_mod::i_homog_areas;
  using mphys_inputs_mod::i_sg_correl;
  using mphys_inputs_mod::i_update_precfrac;
  using mphys_inputs_mod::l_diff_icevt;
  using mphys_inputs_mod::l_mcr_precfrac;
  using mphys_inputs_mod::l_subgrid_graupel_frac;
  constexpr int ice_type_offset = 20;  // mphys_constants_mod
  if (free_tracers_inputs_mod::l_wtrac) throw std::runtime_error("lsp_melting: l_wtrac not ported");
  svec<float> qcf_nofall(points), m_1(points), m_0p5_dip3(points), m_0p5_dicp3(points), temp7(points),
      dpr(points), area_inc(points), qprec(points);
  svec<int> ix(points + 1);
  float tempw, pr02, delta_cf, delta_cff, rf_final, area_new, tmp;
  const int cry_offset = ice_type * ice_type_offset;

  for (int i = 1; i <= points; ++i) qcf_nofall[i - 1] = qcf[i - 1] * ice_nofall[i - 1];

  if (l_psd) {
    lsp_moments(points, rho, t, qcf_nofall.data(), cficei, cx[84], m_1.data());
    if (!l_diff_icevt) {
      lsp_moments(points, rho, t, qcf_nofall.data(), cficei, cx[85], m_0p5_dip3.data());
    } else {
      lsp_moments(points, rho, t, qcf_nofall.data(), cficei, cx[185], m_0p5_dicp3.data());
      lsp_moments(points, rho, t, qcf_nofall.data(), cficei, cx[85], m_0p5_dip3.data());
    }
  }

  int npts = 0;
  for (int i = 1; i <= points; ++i) {
    if (qcf_nofall[i - 1] > m0_ && t[i - 1] > zerodegc) {
      npts = npts + 1;
      ix[npts] = i;
    } else {
      dpr[i - 1] = zero;
    }
  }

  for (int c = 1; c <= npts; ++c) {
    const int j = ix[c] - 1;
    if (ice_type == 3) {
      tempw = fmax2(qsl[j] - q[j], zero);
    } else {
      tempw = area_ice[j] * fmax2(qsl[j] - q_ice[j], zero) * cficei[j];
    }
    temp7[j] = t[j] - zerodegc - tempw * (tw1 + tw2 * (p[j] - tw3) - tw4 * (t[j] - tw5));
    temp7[j] = fmax2(temp7[j], zero);
  }

  if (l_psd) {
    for (int c = 1; c <= npts; ++c) {
      const int j = ix[c] - 1;
      if (!l_diff_icevt) {
        dpr[j] = rhor[j] * constp[90] * timestep *
                 (constp[84] * m_1[j] * corr2[j] + constp[85] * rocor[j] * m_0p5_dip3[j]);
      } else {
        if (l_use_agg_vt[j]) {
          dpr[j] = rhor[j] * constp[90] * timestep *
                   (constp[84] * m_1[j] * corr2[j] + constp[85] * rocor[j] * m_0p5_dip3[j]);
        } else {
          dpr[j] = rhor[j] * constp[90] * timestep *
                   (constp[84] * m_1[j] * corr2[j] + constp[185] * rocor[j] * m_0p5_dicp3[j]);
        }
      }
    }
  } else {
    for (int c = 1; c <= npts; ++c) {
      const int j = ix[c] - 1;
      if (ice_type == 3) {
        pr02 = rho[j] * qcf_nofall[j] * constp[5 + cry_offset] * tcgi[j];
      } else {
        pr02 = rho[j] * qcf_nofall[j] * cficei[j] * constp[5 + cry_offset] * tcgi[j];
      }
      dpr[j] = tcg[j] * constp[14 + cry_offset] * timestep *
               (constp[7 + cry_offset] * corr2[j] * frpow(pr02, cx[4 + cry_offset]) +
                constp[8 + cry_offset] * rocor[j] * frpow(pr02, cx[5 + cry_offset])) *
               rhor[j];
    }
  }

  for (int c = 1; c <= npts; ++c) {
    const int j = ix[c] - 1;
    dpr[j] = temp7[j] * (one - one / (one + dpr[j] * lfrcp_)) / lfrcp_;
    dpr[j] = fmin2(dpr[j], qcf[j]);
    ptransfer[j] = ptransfer[j] + dpr[j] * one_over_tsi;
    qcf[j] = qcf[j] - dpr[j];
    qrain[j] = qrain[j] + dpr[j];
    t[j] = t[j] - dpr[j] * lfrcp_;
  }

  if (!l_mcr_precfrac) {
    for (int c = 1; c <= npts; ++c) {
      const int j = ix[c] - 1;
      if (dpr[j] > zero) {
        rf_final = fmax2(fmax2(rainfrac[j], cff[j]), frac_ice_above[j]);
        rftransfer[j] = rftransfer[j] + (rf_final - rainfrac[j]);
        rainfrac[j] = rf_final;
        rain_liq[j] = fmin2(area_liq[j], rainfrac[j]);
        rain_mix[j] = fmin2(area_mix[j], rainfrac[j] - rain_liq[j]);
        rain_ice[j] = fmin2(area_ice[j], rainfrac[j] - rain_liq[j] - rain_mix[j]);
        rain_clear[j] = rainfrac[j] - rain_liq[j] - rain_mix[j] - rain_ice[j];
        rain_clear[j] = fmin2(area_clear[j], rain_clear[j]);
      }
    }
  }

  if (ice_type != 3) {
    for (int c = 1; c <= npts; ++c) {
      const int j = ix[c] - 1;
      delta_cff = -cff[j] * dpr[j] / qcft[j];
      delta_cf = delta_cff * area_ice[j] * cficei[j];
      cftransfer[j] = cftransfer[j] + delta_cf * one_over_tsi;
      cfftransfer[j] = cfftransfer[j] + delta_cff * one_over_tsi;
      cf[j] = cf[j] + delta_cf;
      cff[j] = cff[j] + delta_cff;
    }
  }

  if (l_mcr_precfrac && !(ice_type == 3 && l_subgrid_graupel_frac)) {
    if (i_update_precfrac == i_homog_areas) {
      for (int c = 1; c <= npts; ++c) {
        const int j = ix[c] - 1;
        area_new = fmax2(zero, area_mix[j] - rain_mix[j]) + fmax2(zero, area_ice[j] - rain_ice[j]);
        tmp = one / fmax2(rain_mix[j] + rain_ice[j] + area_new, small_number);
        dqprec_mix[j] = dqprec_mix[j] + dpr[j] * rain_mix[j] * tmp;
        dqprec_ice[j] = dqprec_ice[j] + dpr[j] * rain_ice[j] * tmp;
        dqprec_new[j] = dqprec_new[j] + dpr[j] * area_new * tmp;
        rain_new[j] = fmax2(rain_new[j], area_new);
      }
    } else if (i_update_precfrac == i_sg_correl) {
      for (int i = 1; i <= points; ++i) {
        const int j = i - 1;
        qprec[j] = fmax2(qrain[j] - dpr[j], zero);
        dpr[j] = fmax2(qrain[j], zero) - qprec[j];
        area_inc[j] = area_mix[j] + area_ice[j];
      }
      if (l_subgrid_graupel_frac) {
        for (int i = 1; i <= points; ++i) qprec[i - 1] = qprec[i - 1] + fmax2(qgraup[i - 1], zero);
      }
      lsp_combine_precfrac(points, qprec.data(), dpr.data(), precfrac_k, area_inc.data());
    }
  }
}

}  // namespace lfric::physics
