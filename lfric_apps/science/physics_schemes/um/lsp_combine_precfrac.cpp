// lsp_combine_precfrac (UM large_scale_precipitation/lsp_combine_precfrac.f90).
#include "science/physics_schemes/um/lsp_combine_precfrac.hpp"

#include <cmath>

#include "support/fortran32.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

// lsp_combine_precfrac
void lsp_combine_precfrac(int points, const float* mass1, const float* mass2, float* frac1, const float* frac2) {
  using mphys_inputs_mod::i_homog_areas;
  using mphys_inputs_mod::i_sg_correl;
  using mphys_inputs_mod::i_update_precfrac;
  float tmp, tmp1, tmp2;

  if (i_update_precfrac == i_homog_areas) {
    for (int i = 1; i <= points; ++i) {
      const int j = i - 1;
      if (mass2[j] > zero) {
        if (mass1[j] > zero) {
          if (frac2[j] > frac1[j]) {
            tmp = mass1[j] / (mass1[j] + mass2[j]);
            frac1[j] = frac2[j] * (frac1[j] / fmax2(frac1[j] + (frac2[j] - frac1[j]) * tmp * tmp, small_number));
          } else {
            tmp = mass2[j] / (mass1[j] + mass2[j]);
            frac1[j] = frac1[j] * (frac2[j] / fmax2(frac2[j] + (frac1[j] - frac2[j]) * tmp * tmp, small_number));
          }
        } else {
          frac1[j] = frac2[j];
        }
      } else {
        if (!(mass1[j] > zero)) frac1[j] = zero;
      }
    }
  } else if (i_update_precfrac == i_sg_correl) {
    for (int i = 1; i <= points; ++i) {
      const int j = i - 1;
      if (mass2[j] > zero) {
        if (mass1[j] > zero) {
          tmp1 = mass1[j] / (mass1[j] + mass2[j]);
          tmp2 = mass2[j] / (mass1[j] + mass2[j]);
          tmp = tmp1 * std::sqrt(frac2[j]) + tmp2 * std::sqrt(frac1[j]);
          if (frac2[j] > frac1[j]) {
            frac1[j] = frac2[j] * (frac1[j] / fmax2(tmp * tmp, small_number));
          } else {
            frac1[j] = frac1[j] * (frac2[j] / fmax2(tmp * tmp, small_number));
          }
        } else {
          frac1[j] = frac2[j];
        }
      } else {
        if (!(mass1[j] > zero)) frac1[j] = zero;
      }
    }
  }
}

}  // namespace lfric::physics
