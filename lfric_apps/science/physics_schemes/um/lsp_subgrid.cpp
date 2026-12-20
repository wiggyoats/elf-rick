// lsp_subgrid (UM large_scale_precipitation/lsp_subgrid.f90), with the prognostic precipitation
// fraction (l_mcr_precfrac), without water tracers.
#include "science/physics_schemes/um/lsp_subgrid.hpp"

#include <stdexcept>

#include "support/fortran32.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/science_fixes_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

namespace {

// lsp_subgrid_mod: lsp_qclear_32b
void lsp_qclear(const float* q, const float* qsmr, const float* qsmr_wat, const float* qcf,
                const float* cloud_liq_frac, const float* cloud_frac, const float* rhcrit, float* q_clear, int npnts) {
  const float ice_width_prec = float(cloud_inputs_mod::ice_width);
  const bool l_subgrid_qv = cloud_inputs_mod::l_subgrid_qv;
  for (int k = 1; k <= npnts; ++k) {
    const int j = k - 1;
    float area_ice = fmax2(cloud_frac[j] - cloud_liq_frac[j], 0.0f);
    if (cloud_liq_frac[j] < 1.0f) {
      float qa = (q[j] - cloud_liq_frac[j] * qsmr_wat[j]) / (1.0f - cloud_liq_frac[j]);
      float width = 2.0f * (1.0f - rhcrit[j]) * qsmr_wat[j] *
                    fmax2((1.0f - 0.5f * qcf[j] / (ice_width_prec * qsmr_wat[j])), 0.001f);
      width = fmin2(width, fmax2(2.0f * q[j], 0.001f * qsmr[j]));
      if (area_ice > 0.0f) {
        if (l_subgrid_qv) {
          q_clear[j] = qa - 0.5f * width * area_ice;
        } else {
          q_clear[j] = qa;
        }
      } else {
        q_clear[j] = qa;
      }
    } else {
      q_clear[j] = q[j];
    }
  }
}

}  // namespace

// lsp_subgrid
void lsp_subgrid(int points, float* q, float* qcf_cry, float* qcf_agg, const float* qcftot, float* t,
                 const float* qsl, const float* qs, const float* snow_cry, const float* snow_agg,
                 const float* cry_nofall, const float* agg_nofall, float* q_ice, float* q_clear, float* q_ice_1,
                 float* q_ice_2, float* area_liq, float* area_mix, float* area_ice, float* area_clear,
                 float* area_ice_1, float* area_ice_2, float* areamix_over_cfliq, float* rain_liq, float* rain_mix,
                 float* rain_ice, float* rain_clear, float* cftot, const float* cfliq, float* cfice, float* cficei,
                 float* cf, float* cff, float* rainfrac, float* rainfraci, const float* precfrac_k, float* rain_new,
                 float* dqprec_liq, float* dqprec_mix, float* dqprec_ice, float* dqprec_clear, float* dqprec_new,
                 float lsrcp, const float* rhcpt) {
  using mphys_inputs_mod::i_homog_areas;
  using mphys_inputs_mod::i_update_precfrac;
  using mphys_inputs_mod::l_mcr_precfrac;
  const bool l_subgrid_qv = cloud_inputs_mod::l_subgrid_qv;
  float width = 0.0f, temp7;

  if (l_mcr_precfrac) {
    for (int i = 1; i <= points; ++i) {
      const int j = i - 1;
      rainfrac[j] = fmax2(precfrac_k[j], 0.001f);
      rainfraci[j] = one / rainfrac[j];
      rain_new[j] = zero;
    }
    if (i_update_precfrac == i_homog_areas) {
      for (int i = 1; i <= points; ++i) {
        const int j = i - 1;
        dqprec_liq[j] = zero;
        dqprec_mix[j] = zero;
        dqprec_ice[j] = zero;
        dqprec_clear[j] = zero;
        dqprec_new[j] = zero;
      }
    }
  }

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    cfice[j] = fmax2(cff[j], 0.001f);
    cficei[j] = one / cfice[j];
    cftot[j] = cf[j];
    cftot[j] = fmin2(fmax2(cftot[j], cfice[j]), (cfice[j] + cfliq[j]));

    area_liq[j] = fmax2(cftot[j] - cfice[j], zero);
    area_mix[j] = fmax2(cfice[j] + cfliq[j] - cftot[j], zero);
    if (cfliq[j] != zero) {
      areamix_over_cfliq[j] = area_mix[j] / cfliq[j];
    }

    if (cfice[j] == cftot[j]) {
      area_mix[j] = cfliq[j];
      areamix_over_cfliq[j] = one;
    }

    if (area_mix[j] < 0.0001f) {
      area_mix[j] = zero;
      areamix_over_cfliq[j] = zero;
    }

    if (l_mcr_precfrac) {
      area_liq[j] = cfliq[j] - area_mix[j];
    }

    area_ice[j] = fmax2(cftot[j] - cfliq[j], zero);
    area_clear[j] = fmax2(one - cftot[j], zero);

    rain_liq[j] = fmax2(fmin2(area_liq[j], rainfrac[j]), zero);
    rain_mix[j] = fmax2(fmin2(area_mix[j], rainfrac[j] - rain_liq[j]), zero);
    rain_ice[j] = fmax2(fmin2(area_ice[j], rainfrac[j] - rain_liq[j] - rain_mix[j]), zero);
    rain_clear[j] = fmax2(rainfrac[j] - rain_liq[j] - rain_mix[j] - rain_ice[j], zero);
  }

  if (science_fixes_mod::l_fix_mcr_frac_ice) {
    for (int i = 1; i <= points; ++i) {
      const int j = i - 1;
      if (qcf_agg[j] > zero || qcf_cry[j] > zero || snow_agg[j] > zero || snow_cry[j] > zero) {
        cff[j] = cfice[j];
        cf[j] = cftot[j];
      }
    }
  }

  lsp_qclear(q, qs, qsl, qcftot, cfliq, cftot, rhcpt, q_clear, points);

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    width = one;
    if (cfliq[j] < one) {
      if (area_ice[j] > zero) {
        if (l_subgrid_qv) {
          width = two * (one - rhcpt[j]) * qsl[j] *
                  fmax2((one - half * qcftot[j] / (ice_width * qsl[j])), 0.001f);
          width = fmin2(width, fmax2(two * q[j], 0.001f * qs[j]));
          q_ice[j] = (q[j] - cfliq[j] * qsl[j] - area_clear[j] * q_clear[j]) / area_ice[j];
        } else {
          q_ice[j] = q_clear[j];
        }
      } else {
        q_ice[j] = zero;
      }
    } else {
      q_clear[j] = zero;
      q_ice[j] = zero;
    }

    if ((qcf_cry[j] * cry_nofall[j] + qcf_agg[j] * agg_nofall[j]) < qcfmin) {
      if (t[j] > zerodegc || (q_ice[j] <= qs[j] && area_mix[j] <= zero) || (qcf_cry[j] + qcf_agg[j]) < zero) {
        q[j] = q[j] + qcf_cry[j] + qcf_agg[j];
        t[j] = t[j] - lsrcp * (qcf_cry[j] + qcf_agg[j]);
        qcf_cry[j] = zero;
        qcf_agg[j] = zero;
      }
    }

    if (q_ice[j] > qs[j]) {
      area_ice_1[j] = area_ice[j];
      area_ice_2[j] = zero;
      q_ice_1[j] = q_ice[j];
      q_ice_2[j] = qs[j];
    } else {
      area_ice_1[j] = zero;
      area_ice_2[j] = area_ice[j];
      q_ice_1[j] = qs[j];
      q_ice_2[j] = q_ice[j];
    }

    if (l_subgrid_qv) {
      if (area_ice[j] > zero) {
        temp7 = half * area_ice[j] + (q_ice[j] - qs[j]) / width;
        if (temp7 > zero && temp7 < area_ice[j]) {
          area_ice_1[j] = temp7;
          area_ice_2[j] = area_ice[j] - area_ice_1[j];
          q_ice_1[j] = qs[j] + half * area_ice_1[j] * width;
          q_ice_2[j] = qs[j] - half * area_ice_2[j] * width;
        }
      }
    }
  }
}

}  // namespace lfric::physics
