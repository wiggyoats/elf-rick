// lsp_evap (UM large_scale_precipitation/lsp_evap.f90).
// Ported: prognostic rain (l_mcr_qrain) with the prognostic precipitation fraction.
#include "support/scratch_alloc.hpp"
#include "science/physics_schemes/um/lsp_evap.hpp"

#include <stdexcept>
#include <vector>

#include "support/fortran32.hpp"
#include "science/physics_schemes/um/lsp_evap_precfrac.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

// lsp_evap
void lsp_evap(int points, float timestep, const float* p, float* q, float* qrain, float* t, const float* qgraup,
              const float* q_ice, const float* q_clear, float* rainfrac, float* rain_liq, float* rain_mix,
              float* rain_ice, float* rain_clear, const float* rho, const float* /*corr*/, const float* corr2,
              const float* rocor, const float* /*dhir*/, float lcrcp, const float* lheat_correc_liq,
              const float* qsl, const float* esw, const float* rain_nofall, float* ptransfer, float* rftransfer,
              float one_over_tsi, float* dqprec_ice, float* dqprec_clear, float* precfrac_k) {
  using mphys_inputs_mod::l_mcr_qrain;
  using mphys_inputs_mod::l_mcr_precfrac;
  using mphys_inputs_mod::l_warm_new;
  using mphys_inputs_mod::heavy_rain_evap_fac;
  if (!l_mcr_qrain) throw std::runtime_error("lsp_evap: .not. l_mcr_qrain not ported");
  using mphys_inputs_mod::l_subgrid_graupel_frac;
  svec<float> dpr(points), pr04(points);
  svec<int> ix(points + 1);
  float lamr1, lamr2, lamr3, temp7;
  int npts;

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    if ((qrain[j] * rain_nofall[j] < qcfmin && !l_warm_new) || (qrain[j] * rain_nofall[j] < m0 && l_warm_new)) {
      dpr[j] = qrain[j];
      t[j] = t[j] - lcrcp * dpr[j];
      q[j] = q[j] + dpr[j];
      qrain[j] = zero;
      ptransfer[j] = ptransfer[j] + dpr[j] * one_over_tsi;
      if (!l_mcr_precfrac) {
        rftransfer[j] = rftransfer[j] - rainfrac[j] * one_over_tsi;
        rainfrac[j] = zero;
        rain_liq[j] = zero;
        rain_mix[j] = zero;
        rain_ice[j] = zero;
        rain_clear[j] = zero;
      }
    }
  }

  npts = 0;
  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    if (qrain[j] > zero && rainfrac[j] > zero && (rain_clear[j] > zero || rain_ice[j] > zero)) {
      npts = npts + 1;
      ix[npts] = i;
    }
  }

  for (int c = 1; c <= npts; ++c) {
    const int i = ix[c];
    const int j = i - 1;
    pr04[j] = ((apb4 - apb5 * t[j]) * esw[j] + apb6 * p[j] * fipow(t[j], 3));
    lamr1 = qrain[j] * rain_nofall[j] * constp[50] * rho[j] / (rainfrac[j]);
    lamr2 = frpow(lamr1, (cx[47] * cx[52]));
    lamr3 = frpow(lamr1, (cx[49] * cx[52]));
    dpr[j] = constp[46] * fipow(t[j], 2) * esw[j] * timestep;
    dpr[j] = dpr[j] * ((float(heavy_rain_evap_fac) * rocor[j] * lamr1) + (constp[47] * corr2[j] * lamr2) +
                       (constp[48] * rocor[j] * lamr3));
  }

  for (int c = 1; c <= npts; ++c) {
    const int i = ix[c];
    const int j = i - 1;
    temp7 = (q_ice[j] - qsl[j]) * rain_ice[j] + (q_clear[j] - qsl[j]) * rain_clear[j];
    dpr[j] = dpr[j] * fmax2(-temp7 * lheat_correc_liq[j], zero) / (qsl[j] * rho[j] * pr04[j] + dpr[j]);
    if (rain_mix[j] > zero || rain_liq[j] > zero) {
      dpr[j] = fmin2(dpr[j], qrain[j] * (rain_ice[j] + rain_clear[j]) / rainfrac[j]);
    } else {
      dpr[j] = fmin2(dpr[j], qrain[j]);
    }
  }

  if (l_mcr_precfrac) {
    lsp_evap_precfrac(points, npts, ix.data(), l_subgrid_graupel_frac, rainfrac, rain_clear, rain_ice, dqprec_clear,
                      dqprec_ice, qrain, qgraup, dpr.data(), precfrac_k);
  }

  for (int c = 1; c <= npts; ++c) {
    const int i = ix[c];
    const int j = i - 1;
    ptransfer[j] = ptransfer[j] + dpr[j] * one_over_tsi;
    qrain[j] = qrain[j] - dpr[j];
    q[j] = q[j] + dpr[j];
    t[j] = t[j] - dpr[j] * lcrcp;
  }
}

}  // namespace lfric::physics
