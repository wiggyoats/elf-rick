// lsp_evap_snow (UM large_scale_precipitation/lsp_evap_snow.f90).
// Water tracers (l_wtrac) are not ported.
#include "support/scratch_alloc.hpp"
#include "science/physics_schemes/um/lsp_evap_snow.hpp"

#include <stdexcept>
#include <vector>

#include "support/fortran32.hpp"
#include "science/physics_schemes/um/lsp_moments.hpp"
#include "science/physics_schemes/um/modules/free_tracers_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

// lsp_evap_snow
void lsp_evap_snow(int points, float timestep, float* q, const float* q_ice, float* qcf, const float* qcft, float* t,
                   const float* p, const float* esw, const float* qsl, const float* area_ice, const float* cficei,
                   float* cf, float* cff, const float* rho, const float* tcg, const float* tcgi, const float* corr2,
                   const float* rocor, const float* ice_nofall, const float* lheat_correc_liq, float lsrcp,
                   int ice_type, bool l_psd, float* ptransfer, float one_over_tsi, float* cftransfer,
                   float* cfftransfer, const bool* l_use_agg_vt) {
  using mphys_inputs_mod::l_diff_icevt;
  constexpr int ice_type_offset = 20;  // mphys_constants_mod
  if (free_tracers_inputs_mod::l_wtrac) throw std::runtime_error("lsp_evap_snow: l_wtrac not ported");
  svec<float> qcf_nofall(points), m_1(points), m_0p5_dip3(points), m_0p5_dicp3(points);
  const int cry_offset = ice_type * ice_type_offset;
  float pr04, dpr, pr02, tempw, deltacf;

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

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    if (qcf_nofall[j] > m0 && t[j] > zerodegc) {
      pr04 = ((apb4 - apb5 * t[j]) * esw[j] + apb6 * p[j] * fipow(t[j], 3));
      if (l_psd) {
        if (!l_diff_icevt) {
          dpr = constp[83] * timestep * fipow(t[j], 2) * esw[j] *
                (constp[84] * m_1[j] * corr2[j] + constp[85] * rocor[j] * m_0p5_dip3[j]) /
                (qsl[j] * rho[j] * pr04);
        } else {
          if (l_use_agg_vt[j]) {
            dpr = constp[83] * timestep * fipow(t[j], 2) * esw[j] *
                  (constp[84] * m_1[j] * corr2[j] + constp[85] * rocor[j] * m_0p5_dip3[j]) /
                  (qsl[j] * rho[j] * pr04);
          } else {
            dpr = constp[83] * timestep * fipow(t[j], 2) * esw[j] *
                  (constp[84] * m_1[j] * corr2[j] + constp[185] * rocor[j] * m_0p5_dicp3[j]) /
                  (qsl[j] * rho[j] * pr04);
          }
        }
      } else {
        pr02 = rho[j] * qcf_nofall[j] * cficei[j] * constp[5 + cry_offset] * tcgi[j];
        dpr = tcg[j] * constp[6 + cry_offset] * fipow(t[j], 2) * esw[j] * timestep *
              (constp[7 + cry_offset] * corr2[j] * frpow(pr02, cx[4 + cry_offset]) +
               constp[8 + cry_offset] * rocor[j] * frpow(pr02, cx[5 + cry_offset])) /
              (qsl[j] * rho[j] * pr04);
      }

      tempw = area_ice[j] * (qsl[j] - q_ice[j]);
      dpr = dpr * tempw;
      dpr = fmax2(fmin2(dpr, tempw * lheat_correc_liq[j]), zero);
      dpr = fmin2(dpr, qcf[j]);
      ptransfer[j] = ptransfer[j] + dpr * one_over_tsi;

      deltacf = (-cff[j] * dpr / qcft[j]);
      cftransfer[j] = cftransfer[j] + deltacf * one_over_tsi;
      cfftransfer[j] = cfftransfer[j] + deltacf * one_over_tsi;
      cf[j] = cf[j] + deltacf;
      cff[j] = cff[j] + deltacf;

      qcf[j] = qcf[j] - dpr;
      q[j] = q[j] + dpr;
      t[j] = t[j] - dpr * lsrcp;
    }
  }
}

}  // namespace lfric::physics
