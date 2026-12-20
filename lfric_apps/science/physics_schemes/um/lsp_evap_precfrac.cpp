// lsp_evap_precfrac (UM large_scale_precipitation/lsp_evap_precfrac.f90).
#include "science/physics_schemes/um/lsp_evap_precfrac.hpp"

#include <cmath>

#include "support/fortran32.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

// lsp_evap_precfrac
void lsp_evap_precfrac(int /*points*/, int npts, const int* ix, bool l_qpr2, const float* rainfrac,
                       const float* rain_clear, const float* rain_ice, float* dqprec_clear, float* dqprec_ice,
                       const float* qpr, const float* qpr2, const float* dqpr, float* precfrac_k) {
  using mphys_inputs_mod::i_homog_areas;
  using mphys_inputs_mod::i_sg_correl;
  using mphys_inputs_mod::i_update_precfrac;
  float frac;

  if (i_update_precfrac == i_homog_areas) {
    for (int c = 1; c <= npts; ++c) {
      const int j = ix[c] - 1;
      frac = rain_ice[j] / fmax2(rain_ice[j] + rain_clear[j], small_number);
      dqprec_clear[j] = dqprec_clear[j] + (one - frac) * dqpr[j];
      dqprec_ice[j] = dqprec_ice[j] - frac * dqpr[j];
    }
  } else if (i_update_precfrac == i_sg_correl) {
    if (l_qpr2) {
      for (int c = 1; c <= npts; ++c) {
        const int j = ix[c] - 1;
        frac = fmax2(fmin2((rain_ice[j] + rain_clear[j]) / rainfrac[j], one), small_number);
        precfrac_k[j] = precfrac_k[j] * (one - frac + frac * std::sqrt((fmax2(qpr2[j], zero) * frac +
                                                                        fmax2(qpr[j] * frac - dqpr[j], zero)) /
                                                                       ((fmax2(qpr2[j], zero) + qpr[j]) * frac)));
      }
    } else {
      for (int c = 1; c <= npts; ++c) {
        const int j = ix[c] - 1;
        frac = fmax2(fmin2((rain_ice[j] + rain_clear[j]) / rainfrac[j], one), small_number);
        precfrac_k[j] =
            precfrac_k[j] * (one - frac + frac * std::sqrt(fmax2(qpr[j] * frac - dqpr[j], zero) / (qpr[j] * frac)));
      }
    }
  }
}

}  // namespace lfric::physics
