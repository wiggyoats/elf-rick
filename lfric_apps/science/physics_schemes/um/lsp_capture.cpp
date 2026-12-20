// lsp_capture (UM large_scale_precipitation/lsp_capture.f90).
// Ported: the generic ice PSD (l_psd) with prognostic rain; water tracers are not ported.
#include "support/scratch_alloc.hpp"
#include "science/physics_schemes/um/lsp_capture.hpp"

#include <cmath>
#include <stdexcept>
#include <vector>

#include "support/fortran32.hpp"
#include "science/physics_schemes/um/lsp_moments.hpp"
#include "science/physics_schemes/um/modules/free_tracers_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

// lsp_capture
void lsp_capture(int points, float timestep, float* qcf, float* qrain, float* qgraup, float* t, const float* cficei,
                 float* rainfrac, float* rain_liq, float* rain_mix, float* rain_ice, float* rain_clear,
                 const float* rho, const float* rhor, float m0_, const float* /*tcg*/, const float* /*tcgi*/,
                 const float* corr, const float* /*dhir*/, const float* ice_nofall, const float* rain_nofall,
                 float lfrcp_, int ice_type, bool l_psd, float* ptransfer, float one_over_tsi,
                 const bool* l_use_agg_vt, float* dqprec_mix, float* dqprec_ice, float* precfrac_k) {
  using mphys_inputs_mod::gr_srcols;
  using mphys_inputs_mod::graupel_option;
  using mphys_inputs_mod::i_homog_areas;
  using mphys_inputs_mod::i_sg_correl;
  using mphys_inputs_mod::i_update_precfrac;
  using mphys_inputs_mod::l_diff_icevt;
  using mphys_inputs_mod::l_mcr_precfrac;
  using mphys_inputs_mod::l_mcr_qrain;
  using mphys_inputs_mod::l_subgrid_graupel_frac;
  constexpr int it_cry = 0;
  constexpr float gr_thr = 1.0e-4f;
  if (free_tracers_inputs_mod::l_wtrac) throw std::runtime_error("lsp_capture: l_wtrac not ported");
  if (!l_mcr_qrain) throw std::runtime_error("lsp_capture: .not. l_mcr_qrain not ported");
  if (!l_psd) throw std::runtime_error("lsp_capture: .not. l_psd not ported");

  svec<float> qcf_nofall(points), m_0(points), m_1(points), m_2(points), m_bi(points), m_bi_1(points),
      m_bi_di(points), m_bic_dic(points), dpr(points), dqcf(points), fv1(points), lamr1(points);
  svec<int> ix(points + 1);
  int npts = 0;
  float vr1, vi1, lam4, m_bi_rat, frac;

  for (int i = 1; i <= points; ++i) qcf_nofall[i - 1] = qcf[i - 1] * ice_nofall[i - 1];

  lsp_moments(points, rho, t, qcf_nofall.data(), cficei, zero, m_0.data());
  lsp_moments(points, rho, t, qcf_nofall.data(), cficei, one, m_1.data());
  lsp_moments(points, rho, t, qcf_nofall.data(), cficei, two, m_2.data());
  lsp_moments(points, rho, t, qcf_nofall.data(), cficei, lsprec_mod::bi, m_bi.data());
  lsp_moments(points, rho, t, qcf_nofall.data(), cficei, cx[83], m_bi_1.data());
  if (!l_diff_icevt) {
    lsp_moments(points, rho, t, qcf_nofall.data(), cficei, cx[82], m_bi_di.data());
  } else {
    lsp_moments(points, rho, t, qcf_nofall.data(), cficei, cx[182], m_bic_dic.data());
    lsp_moments(points, rho, t, qcf_nofall.data(), cficei, cx[82], m_bi_di.data());
  }

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    if (qcf_nofall[j] > m0_ && qrain[j] > zero && (rain_mix[j] + rain_ice[j]) > zero && t[j] < zerodegc) {
      npts = npts + 1;
      ix[npts] = i;
    }
  }

  for (int c = 1; c <= npts; ++c) {
    const int j = ix[c] - 1;
    lamr1[j] = frpow(rho[j] * constp[50] * qrain[j] * rain_nofall[j] / rainfrac[j], cx[52]);
  }

  for (int c = 1; c <= npts; ++c) {
    const int j = ix[c] - 1;
    vr1 = (frpow(lamr1[j], cx[45]) / (constp[53] * rainfrac[j])) *
          ((constp[54] / frpow(lamr1[j] + cx[56], cx[59])) + (constp[55] / frpow(lamr1[j] + cx[57], cx[60])));
    if (!l_diff_icevt) {
      vi1 = constp[82] * corr[j] * m_bi_di[j] / (rho[j] * qcf_nofall[j] * cficei[j]);
    } else {
      if (l_use_agg_vt[j]) {
        vi1 = constp[82] * corr[j] * m_bi_di[j] / (rho[j] * qcf_nofall[j] * cficei[j]);
      } else {
        vi1 = constp[182] * corr[j] * m_bic_dic[j] / (rho[j] * qcf_nofall[j] * cficei[j]);
      }
    }
    fv1[j] = fmax2(std::fabs(vr1 - vi1), (vr1 + vi1) / 8.0f);
  }

  for (int c = 1; c <= npts; ++c) {
    const int j = ix[c] - 1;
    dpr[j] = constp[86] * fv1[j] * timestep * rhor[j] * (rain_mix[j] + rain_ice[j]) * frpow(lamr1[j], -cx[46]) *
             (frpow(lamr1[j], cx[43]) * constp[87] * m_0[j] + frpow(lamr1[j], cx[44]) * constp[88] * m_1[j] +
              frpow(lamr1[j], cx[45]) * constp[89] * m_2[j]);
  }

  for (int c = 1; c <= npts; ++c) {
    const int j = ix[c] - 1;
    if (rain_liq[j] > zero || rain_clear[j] > zero) {
      dpr[j] = fmin2(dpr[j], qrain[j] * (rain_mix[j] + rain_ice[j]) / rainfrac[j]);
    } else {
      dpr[j] = fmin2(dpr[j], qrain[j]);
    }
    ptransfer[j] = ptransfer[j] + dpr[j] * one_over_tsi;
  }

  for (int c = 1; c <= npts; ++c) {
    const int j = ix[c] - 1;
    if (graupel_option == gr_srcols) {
      m_bi_rat = m_bi_1[j] / m_bi[j];
      lam4 = 4.0f * lamr1[j];
      if (m_bi_rat >= lam4) {
        qcf[j] = qcf[j] + dpr[j];
        dqcf[j] = dpr[j];
      } else {
        qgraup[j] = qgraup[j] + dpr[j];
        dqcf[j] = zero;
      }
    } else {
      qcf[j] = qcf[j] + dpr[j];
      dqcf[j] = dpr[j];
    }
  }
  (void)ice_type; (void)it_cry; (void)gr_thr;

  for (int c = 1; c <= npts; ++c) {
    const int j = ix[c] - 1;
    qrain[j] = qrain[j] - dpr[j];
    t[j] = t[j] + dpr[j] * lfrcp_;
  }

  if (l_mcr_precfrac) {
    if (l_subgrid_graupel_frac) {
      if (i_update_precfrac == i_homog_areas) {
        for (int c = 1; c <= npts; ++c) {
          const int j = ix[c] - 1;
          frac = rain_ice[j] / fmax2(rain_ice[j] + rain_mix[j], small_number);
          dqprec_ice[j] = dqprec_ice[j] - frac * dqcf[j];
          dqprec_mix[j] = dqprec_mix[j] - (one - frac) * dqcf[j];
        }
      } else if (i_update_precfrac == i_sg_correl) {
        for (int c = 1; c <= npts; ++c) {
          const int j = ix[c] - 1;
          if (dqcf[j] > zero) {
            frac = one - (rain_ice[j] + rain_mix[j]) / rainfrac[j];
            precfrac_k[j] =
                precfrac_k[j] * (one - frac * dqcf[j] / (qrain[j] + dqcf[j] + fmax2(qgraup[j], zero)));
          }
        }
      }
    } else {
      if (i_update_precfrac == i_homog_areas) {
        for (int c = 1; c <= npts; ++c) {
          const int j = ix[c] - 1;
          frac = rain_ice[j] / fmax2(rain_ice[j] + rain_mix[j], small_number);
          dqprec_ice[j] = dqprec_ice[j] - frac * dpr[j];
          dqprec_mix[j] = dqprec_mix[j] - (one - frac) * dpr[j];
        }
      } else if (i_update_precfrac == i_sg_correl) {
        for (int c = 1; c <= npts; ++c) {
          const int j = ix[c] - 1;
          frac = one - (rain_ice[j] + rain_mix[j]) / rainfrac[j];
          precfrac_k[j] = precfrac_k[j] * (one - frac * dpr[j] / (qrain[j] + dpr[j]));
        }
      }
    }
  }
}

}  // namespace lfric::physics
