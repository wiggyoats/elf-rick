// lsp_update_precfrac (UM large_scale_precipitation/lsp_update_precfrac.f90).
#include "support/scratch_alloc.hpp"
#include "science/physics_schemes/um/lsp_update_precfrac.hpp"

#include <vector>

#include "support/fortran32.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

// lsp_update_precfrac
void lsp_update_precfrac(int points, const float* rain_liq, const float* rain_mix, const float* rain_ice,
                         const float* rain_clear, const float* rain_new, const float* dqprec_liq,
                         const float* dqprec_mix, const float* dqprec_ice, const float* dqprec_clear,
                         const float* dqprec_new, const float* qrain, const float* qgraup, float* precfrac_k) {
  svec<float> qprec(points);
  float qprec_0, qprec_liq, qprec_mix, qprec_ice, qprec_clear, qprec_new, qprec_bar, qprec_sq_bar;

  if (mphys_inputs_mod::l_subgrid_graupel_frac) {
    for (int i = 1; i <= points; ++i) qprec[i - 1] = qrain[i - 1] + qgraup[i - 1];
  } else {
    for (int i = 1; i <= points; ++i) qprec[i - 1] = qrain[i - 1];
  }

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    if (qprec[j] > zero) {
      qprec_0 = (qprec[j] - (dqprec_liq[j] + dqprec_mix[j] + dqprec_ice[j] + dqprec_clear[j] + dqprec_new[j])) /
                fmax2(rain_liq[j] + rain_mix[j] + rain_ice[j] + rain_clear[j], small_number);
      qprec_liq = qprec_0 + dqprec_liq[j] / fmax2(rain_liq[j], small_number);
      qprec_mix = qprec_0 + dqprec_mix[j] / fmax2(rain_mix[j], small_number);
      qprec_ice = qprec_0 + dqprec_ice[j] / fmax2(rain_ice[j], small_number);
      qprec_clear = qprec_0 + dqprec_clear[j] / fmax2(rain_clear[j], small_number);
      qprec_new = dqprec_new[j] / fmax2(rain_new[j], small_number);

      qprec_liq = fmax2(qprec_liq, zero);
      qprec_mix = fmax2(qprec_mix, zero);
      qprec_ice = fmax2(qprec_ice, zero);
      qprec_clear = fmax2(qprec_clear, zero);
      qprec_new = fmax2(qprec_new, zero);

      qprec_bar = rain_liq[j] * qprec_liq + rain_mix[j] * qprec_mix + rain_ice[j] * qprec_ice +
                  rain_clear[j] * qprec_clear + rain_new[j] * qprec_new;

      if (qprec_bar > small_number) {
        qprec_sq_bar = rain_liq[j] * qprec_liq * qprec_liq + rain_mix[j] * qprec_mix * qprec_mix +
                       rain_ice[j] * qprec_ice * qprec_ice + rain_clear[j] * qprec_clear * qprec_clear +
                       rain_new[j] * qprec_new * qprec_new;
        precfrac_k[j] = qprec_bar * qprec_bar / qprec_sq_bar;
        precfrac_k[j] = fmin2(precfrac_k[j], one);
      }
    }
  }
}

}  // namespace lfric::physics
