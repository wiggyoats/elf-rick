// lsp_riming (UM large_scale_precipitation/lsp_riming.f90).
// Water tracers (l_wtrac) are not ported.
#include "support/scratch_alloc.hpp"
#include "science/physics_schemes/um/lsp_riming.hpp"

#include <memory>
#include <stdexcept>
#include <vector>

#include "support/fortran32.hpp"
#include "science/physics_schemes/um/lsp_combine_precfrac.hpp"
#include "science/physics_schemes/um/lsp_moments.hpp"
#include "science/physics_schemes/um/modules/free_tracers_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/science_fixes_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

// lsp_riming
void lsp_riming(int points, float timestep, float* qcl, float* qcf, float* t, const float* area_liq,
                const float* area_mix, const float* cfliq, const float* cficei, const float* rho, float m0,
                const float* tcg, const float* tcgi, const float* corr, const float* ice_nofall,
                float lfrcp, int ice_type, bool l_psd, float* ptransfer, float one_over_tsi,
                const bool* l_use_agg_vt) {
  using mphys_inputs_mod::l_diff_icevt;
  constexpr float cloud_tol_riming = 0.001f;
  svec<float> qcf_nofall(points), m_2_di(points), m_2_dic(points);
  constexpr int ice_type_offset = 20;  // mphys_constants_mod
  if (free_tracers_inputs_mod::l_wtrac) throw std::runtime_error("lsp_riming: l_wtrac not ported");
  const int cry_offset = ice_type * ice_type_offset;
  const float rime_eff_agg = area_ratio_prefac;
  const float rime_eff_cry = area_ratio_prefac;
  float qclnew, dqi, ic_qcl, qcl_rime, rime_fac;
  const float qcl_min_threshold = cloud_tol_riming * qclmin_rime;
  const float rime_expn_agg = cx[81] + area_ratio_expn;
  const float rime_expn_cry = cx[181] + area_ratio_expn;

  for (int i = 1; i <= points; ++i) qcf_nofall[i - 1] = qcf[i - 1] * ice_nofall[i - 1];

  if (l_psd) {
    if (!l_diff_icevt) {
      lsp_moments(points, rho, t, qcf_nofall.data(), cficei, rime_expn_agg, m_2_di.data());
    } else {
      lsp_moments(points, rho, t, qcf_nofall.data(), cficei, rime_expn_cry, m_2_dic.data());
      lsp_moments(points, rho, t, qcf_nofall.data(), cficei, rime_expn_agg, m_2_di.data());
    }
  }

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    bool l_riming_conditions_met = false;
    if (science_fixes_mod::l_fix_riming && qcf_nofall[j] > m0 && qcl[j] > qcl_min_threshold && t[j] < zerodegc &&
        area_mix[j] > cloud_tol_riming && cfliq[j] > cloud_tol_riming) {
      l_riming_conditions_met = true;
    } else if (qcf_nofall[j] > m0 && qcl[j] > 0.0 && t[j] < zerodegc && area_mix[j] > 0.0 && cfliq[j] > 0.0) {
      l_riming_conditions_met = true;
    }
    if (l_riming_conditions_met) {
      ic_qcl = qcl[j] / cfliq[j];

      if (l_psd) {
        if (!l_diff_icevt) {
          rime_fac = constp[81] * corr[j] * timestep * rime_eff_agg * m_2_di[j];
        } else {
          if (l_use_agg_vt[j]) {
            rime_fac = constp[81] * corr[j] * timestep * rime_eff_agg * m_2_di[j];
          } else {
            rime_fac = constp[181] * corr[j] * timestep * rime_eff_cry * m_2_dic[j];
          }
        }
      } else {
        rime_fac = rime_eff_agg * constp[9 + cry_offset] * tcg[j] * corr[j] * timestep *
                   frpow(rho[j] * qcf_nofall[j] * cficei[j] * constp[5 + cry_offset] * tcgi[j], cx[6 + cry_offset]);
      }

      qcl_rime = ic_qcl + rime_fac * qclmin_rime;

      qclnew = qcl_rime / (one + rime_fac);

      qclnew = fmin2(ic_qcl, qclnew);

      qclnew = qcl[j] * area_liq[j] / cfliq[j] + qclnew * area_mix[j];
      dqi = (qcl[j] - qclnew);

      ptransfer[j] = ptransfer[j] + dqi * one_over_tsi;

      qcf[j] = qcf[j] + dqi;
      t[j] = t[j] + lfrcp * dqi;
      qcl[j] = qclnew;
    }
  }
}

// lsp_riming_sphere
void lsp_riming_sphere(int points, float timestep, float* qcl, float* qcf, float* t, const float* area_liq,
                       const float* area_mix, const float* cfliq, const float* cficei, const float* rho, float m0_,
                       const float* tcg, const float* tcgi, const float* corr, const float* ice_nofall,
                       float lfrcp_, int ice_type, bool l_psd, float* ptransfer, float one_over_tsi,
                       const bool* l_use_agg_vt) {
  using mphys_inputs_mod::l_diff_icevt;
  constexpr int ice_type_offset = 20;  // mphys_constants_mod
  svec<float> qcf_nofall(points), m_2_di(points), m_2_dic(points);
  float qclnew, dqi;
  const int cry_offset = ice_type * ice_type_offset;

  for (int i = 1; i <= points; ++i) qcf_nofall[i - 1] = qcf[i - 1] * ice_nofall[i - 1];

  if (l_psd) {
    if (!l_diff_icevt) {
      lsp_moments(points, rho, t, qcf_nofall.data(), cficei, cx[81], m_2_di.data());
    } else {
      lsp_moments(points, rho, t, qcf_nofall.data(), cficei, cx[181], m_2_dic.data());
      lsp_moments(points, rho, t, qcf_nofall.data(), cficei, cx[81], m_2_di.data());
    }
  }

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    if (qcf_nofall[j] > m0_ && qcl[j] > zero && t[j] < zerodegc && area_mix[j] > zero && cfliq[j] > zero) {
      if (l_psd) {
        if (!l_diff_icevt) {
          qclnew = qcl[j] / (cfliq[j] + cfliq[j] * constp[81] * corr[j] * timestep * m_2_di[j]);
        } else {
          if (l_use_agg_vt[j]) {
            qclnew = qcl[j] / (cfliq[j] + cfliq[j] * constp[81] * corr[j] * timestep * m_2_di[j]);
          } else {
            qclnew = qcl[j] / (cfliq[j] + cfliq[j] * constp[181] * corr[j] * timestep * m_2_dic[j]);
          }
        }
      } else {
        qclnew = qcl[j] / (cfliq[j] + cfliq[j] * constp[9 + cry_offset] * tcg[j] * corr[j] * timestep *
                                          frpow(rho[j] * qcf_nofall[j] * cficei[j] * constp[5 + cry_offset] * tcgi[j],
                                                cx[6 + cry_offset]));
      }

      qclnew = qcl[j] * area_liq[j] / cfliq[j] + qclnew * area_mix[j];
      dqi = (qcl[j] - qclnew);

      ptransfer[j] = ptransfer[j] + dqi * one_over_tsi;

      qcf[j] = qcf[j] + dqi;
      t[j] = t[j] + lfrcp_ * dqi;
      qcl[j] = qclnew;
    }
  }
}

// lsp_riming_graupel
void lsp_riming_graupel(int points, float timestep_mp, float one_over_tsi, const float* qrain, float* qcl,
                        float* qgraup, float* t, const float* cfliq, const float* rho, const float* tcgg,
                        const float* tcggi, const float* corr, float* pgacw, const float* rainfraci,
                        const float* rain_liq, const float* rain_mix, const float* graup_nofall, float* dqprec_liq,
                        float* dqprec_mix, float* precfrac_k) {
  using mphys_inputs_mod::i_homog_areas;
  using mphys_inputs_mod::i_sg_correl;
  using mphys_inputs_mod::i_update_precfrac;
  using mphys_inputs_mod::not_generic_size_dist;
  svec<float> cfliq_rim(points), cfliq_norim(points), dqgraup(points), qprec(points);
  std::unique_ptr<bool[]> l_use_agg_vt(new bool[points]());
  float frac;

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    cfliq_rim[j] = rain_mix[j] + rain_liq[j];
    cfliq_norim[j] = cfliq[j] - cfliq_rim[j];
    l_use_agg_vt[j] = false;
    dqgraup[j] = qgraup[j];
  }

  lsp_riming_sphere(points, timestep_mp, qcl, qgraup, t, cfliq_norim.data(), cfliq_rim.data(), cfliq, rainfraci, rho,
                    m0, tcgg, tcggi, corr, graup_nofall, lfrcp, 3, not_generic_size_dist, pgacw, one_over_tsi,
                    l_use_agg_vt.get());

  if (i_update_precfrac == i_homog_areas) {
    for (int i = 1; i <= points; ++i) {
      const int j = i - 1;
      dqgraup[j] = qgraup[j] - dqgraup[j];
      frac = rain_liq[j] / fmax2(rain_liq[j] + rain_mix[j], small_number);
      dqprec_liq[j] = dqprec_liq[j] + frac * dqgraup[j];
      dqprec_mix[j] = dqprec_mix[j] + (one - frac) * dqgraup[j];
    }
  } else if (i_update_precfrac == i_sg_correl) {
    for (int i = 1; i <= points; ++i) {
      const int j = i - 1;
      qprec[j] = fmax2(dqgraup[j], zero) + fmax2(qrain[j], zero);
      dqgraup[j] = fmax2(qgraup[j], zero) - fmax2(dqgraup[j], zero);
    }
    lsp_combine_precfrac(points, qprec.data(), dqgraup.data(), precfrac_k, cfliq_rim.data());
  }
}

}  // namespace lfric::physics
