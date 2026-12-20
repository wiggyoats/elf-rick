// lsp_tidy (UM large_scale_precipitation/lsp_tidy.f90).
// Ported: one ice prognostic (.not. l_mcr_qcf2), no melting of falling ice crystals, with the
// prognostic precipitation fraction (l_mcr_precfrac) and l_proc_fluxes, no water tracers.
#include "support/scratch_alloc.hpp"
#include "science/physics_schemes/um/lsp_tidy.hpp"

#include <stdexcept>
#include <vector>

#include "support/fortran32.hpp"
#include "science/physics_schemes/um/lsp_combine_precfrac.hpp"
#include "science/physics_schemes/um/modules/free_tracers_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/science_fixes_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

// lsp_tidy
void lsp_tidy(int points, float one_over_tsi, float* q, const float* qcl, float* qcf, float* /*qcf2*/, float* qrain,
              const float* qgraup, float* t, const float* area_liq, const float* area_mix, const float* area_ice,
              const float* cfice, const float* cficei, float* cf, float* cfl, float* cff, float* rainfrac,
              float* rain_liq, float* rain_mix, float* rain_ice, float* rain_clear, const float* q_ice,
              const float* qs, const float* qsl, float* snow_agg, float* /*snow_cry*/, float* rainrate,
              const float* grauprate, const float* rho, const float* rhor, const float* p, float* cttemp,
              const float* dhi, const float* dhir, float* frac_ice_fall, float lcrcp, float lfrcp, float lsrcp,
              float* psdep, float* /*pidep*/, float* psmlt, float* /*pimlt*/, float* prevp, float* cftransfer,
              float* cfltransfer, float* cfftransfer, float* rftransfer, float* precfrac_k,
              float* precfrac_fall) {
  using mphys_inputs_mod::l_mcr_precfrac;
  using mphys_inputs_mod::l_mcr_qcf2;
  using mphys_inputs_mod::l_proc_fluxes;
  using mphys_inputs_mod::l_subgrid_graupel_frac;
  constexpr float smallnum = 2.2e-14f;
  if (l_mcr_qcf2) throw std::runtime_error("lsp_tidy: l_mcr_qcf2 not ported");
  if (free_tracers_inputs_mod::l_wtrac) throw std::runtime_error("lsp_tidy: l_wtrac not ported");
  float dpr, cfnew, cflnew, cffnew;
  svec<float> drainrate_melt(points), precrate(points);

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    if ((qrain[j] <= qcfmin && qcl[j] < 1.0e-16f) || qrain[j] < zero) {
      dpr = qrain[j];
      if (l_proc_fluxes) {
        dpr = dpr + rainrate[j] * dhi[j] * rhor[j];
        rainrate[j] = zero;
      }
      q[j] = q[j] + dpr;
      t[j] = t[j] - dpr * lcrcp;
      qrain[j] = zero;
      if (!l_mcr_precfrac) {
        rainfrac[j] = zero;
        rain_liq[j] = zero;
        rain_mix[j] = zero;
        rain_ice[j] = zero;
        rain_clear[j] = zero;
        rftransfer[j] = rftransfer[j] - rainfrac[j] * one_over_tsi;
      }
      prevp[j] = prevp[j] + dpr * one_over_tsi;
    }

    if ((qcf[j] < qcfmin) && (t[j] > zerodegc || (q_ice[j] <= qs[j] && area_mix[j] < smallnum) || qcf[j] <= zero)) {
      dpr = qcf[j];
      if (l_proc_fluxes) {
        dpr = dpr + snow_agg[j] * dhi[j] * rhor[j];
        snow_agg[j] = zero;
      }
      q[j] = q[j] + dpr;
      t[j] = t[j] - lsrcp * dpr;
      qcf[j] = zero;
      psdep[j] = psdep[j] - dpr * one_over_tsi;
      cfftransfer[j] = -cff[j] * one_over_tsi;
      cftransfer[j] = (cfl[j] - cff[j]) * one_over_tsi;
      cff[j] = zero;
      cf[j] = cfl[j];
      cttemp[j] = t[j];
    }

    cffnew = fmax2(fmin2(cff[j], one), zero);
    cflnew = fmax2(fmin2(cfl[j], one), zero);
    cfnew = fmax2(fmax2(cflnew, cffnew), cf[j]);
    cfnew = fmin2(fmin2(cflnew + cffnew, one), cfnew);

    cfftransfer[j] = cfftransfer[j] + (cffnew - cff[j]) * one_over_tsi;
    cfltransfer[j] = cfltransfer[j] + (cflnew - cfl[j]) * one_over_tsi;
    cftransfer[j] = cftransfer[j] + (cfnew - cf[j]) * one_over_tsi;

    cff[j] = cffnew;
    cfl[j] = cflnew;
    cf[j] = cfnew;
  }

  if (!l_proc_fluxes) {
    if (l_mcr_precfrac) {
      for (int i = 1; i <= points; ++i) drainrate_melt[i - 1] = zero;
    }
    // emergency melting of falling snow
    for (int i = 1; i <= points; ++i) {
      const int j = i - 1;
      if (snow_agg[j] > zero && t[j] > zerodegc) {
        // Melt snow_agg: numerical approximation of the wet bulb temperature excess
        const float tempw = (area_ice[j] * fmax2(qsl[j] - q_ice[j], zero)) * cficei[j];
        float temp7 = (t[j] - zerodegc) - tempw * ((tw1 + tw2 * (p[j] - tw3)) - tw4 * (t[j] - tw5));
        temp7 = fmax2(temp7, zero);
        float dpr_ = temp7 / lfrcp;
        float dpr2 = (dpr_ * rho[j]) * dhir[j];
        dpr_ = fmin2(dpr_, (snow_agg[j] * dhi[j]) * rhor[j]);
        dpr2 = fmin2(dpr2, snow_agg[j]);
        psmlt[j] = psmlt[j] + dpr_ * one_over_tsi;
        snow_agg[j] = snow_agg[j] - dpr2;
        t[j] = t[j] - dpr_ * lfrcp;
        if (l_mcr_precfrac) {
          drainrate_melt[j] = drainrate_melt[j] + dpr2;
        } else {
          qrain[j] = qrain[j] + dpr_;
          if (science_fixes_mod::l_fix_tidy_rainfracs) {
            rftransfer[j] = rftransfer[j] + fmax2(cfice[j] - rainfrac[j], zero) * one_over_tsi;
            rainfrac[j] = fmax2(rainfrac[j], cfice[j]);
            rain_liq[j] = fmin2(area_liq[j], rainfrac[j]);
            rain_mix[j] = fmin2(area_mix[j], rainfrac[j] - rain_liq[j]);
            rain_ice[j] = fmin2(area_ice[j], (rainfrac[j] - rain_liq[j]) - rain_mix[j]);
            rain_clear[j] = ((rainfrac[j] - rain_liq[j]) - rain_mix[j]) - rain_ice[j];
          }
        }
      }
    }
    if (l_mcr_precfrac) {
      if (l_subgrid_graupel_frac) {
        for (int i = 1; i <= points; ++i) precrate[i - 1] = rainrate[i - 1] + grauprate[i - 1];
      } else {
        for (int i = 1; i <= points; ++i) precrate[i - 1] = rainrate[i - 1];
      }
      lsp_combine_precfrac(points, precrate.data(), drainrate_melt.data(), precfrac_fall, frac_ice_fall);
      for (int i = 1; i <= points; ++i) rainrate[i - 1] = rainrate[i - 1] + drainrate_melt[i - 1];
      for (int i = 1; i <= points; ++i) {
        if (snow_agg[i - 1] <= zero) frac_ice_fall[i - 1] = zero;
      }
    }
  }

  if (l_mcr_precfrac) {
    if (l_subgrid_graupel_frac) {
      for (int i = 1; i <= points; ++i) {
        const int j = i - 1;
        if (qrain[j] + qgraup[j] <= zero) precfrac_k[j] = zero;
        if (rainrate[j] + grauprate[j] <= zero) precfrac_fall[j] = zero;
      }
    } else {
      for (int i = 1; i <= points; ++i) {
        const int j = i - 1;
        if (qrain[j] <= zero) precfrac_k[j] = zero;
        if (rainrate[j] <= zero) precfrac_fall[j] = zero;
      }
    }
    for (int i = 1; i <= points; ++i) rainfrac[i - 1] = fmax2(precfrac_k[i - 1], precfrac_fall[i - 1]);
    if (l_subgrid_graupel_frac) {
      for (int i = 1; i <= points; ++i) {
        if (qrain[i - 1] <= zero && rainrate[i - 1] <= zero) rainfrac[i - 1] = zero;
      }
    }
  }
}

}  // namespace lfric::physics
