// lsp_nucleation (UM large_scale_precipitation/lsp_nucleation.f90), with prognostic precipitation
// fraction (l_mcr_precfrac), without heterogeneous freezing of rain (l_het_freezing_rain) and water tracers.
#include "support/scratch_alloc.hpp"
#include "science/physics_schemes/um/lsp_nucleation.hpp"

#include <cmath>
#include <stdexcept>
#include <vector>

#include "support/fortran32.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

// lsp_nucleation
void lsp_nucleation(int points, float /*timestep*/, float* q, float* qcl, const float* tnuc_new, float* qrain,
                    float* qcf, float* qgraup, float* t, const float* qs, const float* qsl, const float* cfliq,
                    const float* area_liq, const float* area_mix, float* cf, float* cfl, float* cff,
                    float* rainfrac, const float* rain_liq, const float* rain_mix, const float* rain_ice,
                    const float* rain_clear, const float* rainfraci, const float* /*rho*/, const float* rhor,
                    const float* lheat_correc_ice, const float* /*corr*/, const float* /*dhir*/,
                    const float* /*rain_nofall*/, float lfrcp, float lsrcp, float* hettransfer,
                    float* /*hettransfer2*/, float* homtransfer, float* homtransfer2, float one_over_tsi,
                    float* /*cftransfer*/, float* cfltransfer, float* cfftransfer, float* rf_transfer_diag,
                    float* dqprec_liq, float* dqprec_mix, float* dqprec_ice, float* dqprec_clear) {
  using mphys_inputs_mod::l_mcr_precfrac;
  using mphys_inputs_mod::l_het_freezing_rain;
  using mphys_inputs_mod::l_progn_tnuc;
  using mphys_inputs_mod::i_homog_areas;
  using mphys_inputs_mod::i_update_precfrac;
  using mphys_inputs_mod::l_subgrid_graupel_frac;
  if (l_het_freezing_rain) throw std::runtime_error("lsp_nucleation: l_het_freezing_rain not ported");
  float dqi, dqil, rhnuc, tnuc_kelvin;
  svec<float> dqprec(points);

  if (l_mcr_precfrac && i_update_precfrac == i_homog_areas) {
    if (l_subgrid_graupel_frac) {
      for (int i = 1; i <= points; ++i) dqprec[i - 1] = qrain[i - 1] + qgraup[i - 1];
    } else {
      for (int i = 1; i <= points; ++i) dqprec[i - 1] = qrain[i - 1];
    }
  }

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    if (t[j] < (zerodegc + thomo) && qcl[j] > zero) {
      cfftransfer[j] = cfftransfer[j] + (cf[j] - cff[j]) * one_over_tsi;
      cfltransfer[j] = cfltransfer[j] - cfl[j] * one_over_tsi;
      cff[j] = cf[j];
      cfl[j] = zero;
      homtransfer[j] = homtransfer[j] + qcl[j] * one_over_tsi;
      qcf[j] = qcf[j] + qcl[j];
      t[j] = t[j] + lfrcp * qcl[j];
      qcl[j] = zero;
    }

    if (t[j] < (zerodegc + thomo) && qrain[j] > zero) {
      cfftransfer[j] = cfftransfer[j] + (cf[j] - cff[j]) * one_over_tsi;
      cff[j] = cf[j];
      if (!l_mcr_precfrac) {
        rf_transfer_diag[j] = rf_transfer_diag[j] - rainfrac[j] * one_over_tsi;
        rainfrac[j] = zero;
      }
      homtransfer2[j] = homtransfer2[j] + qrain[j] * one_over_tsi;
      qcf[j] = qcf[j] + qrain[j];
      t[j] = t[j] + lfrcp * qrain[j];
      qrain[j] = zero;
    }

    if (l_progn_tnuc) {
      tnuc_kelvin = zerodegc + tnuc_new[j];
    } else {
      tnuc_kelvin = zerodegc + tnuc;
    }

    if (t[j] < tnuc_kelvin && area_liq[j] > zero && cfliq[j] > zero) {
      dqi = fmin2(0.01f * std::exp(-0.6f * (t[j] - zerodegc)), 1.0e5f);
      dqi = m0 * dqi * rhor[j];
      rhnuc = (188.92f + 2.81f * (t[j] - zerodegc) + 0.013336f * fipow(t[j] - zerodegc, 2)) * 0.01f;
      rhnuc = fmin2(rhnuc, one) - 0.1f;
      rhnuc = fmax2(qsl[j] * rhnuc, qs[j]);
      dqil = (qcl[j] / cfliq[j] + qsl[j] - rhnuc);
      dqi = fmax2(area_liq[j] * fmin2(dqi, dqil * lheat_correc_ice[j]), zero);
      qcf[j] = qcf[j] + dqi;
      hettransfer[j] = hettransfer[j] + dqi * one_over_tsi;
      if (area_mix[j] > zero) {
        dqil = fmin2(dqi, qcl[j] * area_liq[j] / cfliq[j]);
      } else {
        dqil = fmin2(dqi, qcl[j]);
      }
      qcl[j] = qcl[j] - dqil;
      t[j] = t[j] + lfrcp * dqil;
      dqi = dqi - dqil;
      t[j] = t[j] + lsrcp * dqi;
      q[j] = q[j] - dqi;
      cfftransfer[j] = cfftransfer[j] + (cf[j] - cff[j]) * one_over_tsi;
      cff[j] = cf[j];
    }
  }

  if (l_mcr_precfrac && i_update_precfrac == i_homog_areas) {
    if (l_subgrid_graupel_frac) {
      for (int i = 1; i <= points; ++i) dqprec[i - 1] = qrain[i - 1] + qgraup[i - 1] - dqprec[i - 1];
    } else {
      for (int i = 1; i <= points; ++i) dqprec[i - 1] = qrain[i - 1] - dqprec[i - 1];
    }
    for (int i = 1; i <= points; ++i) {
      const int j = i - 1;
      dqprec_liq[j] = dqprec[j] * rain_liq[j] * rainfraci[j];
      dqprec_mix[j] = dqprec[j] * rain_mix[j] * rainfraci[j];
      dqprec_ice[j] = dqprec[j] * rain_ice[j] * rainfraci[j];
      dqprec_clear[j] = dqprec[j] * rain_clear[j] * rainfraci[j];
    }
  }
}

}  // namespace lfric::physics
