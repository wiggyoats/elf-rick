// lsp_fall_precfrac (UM large_scale_precipitation/lsp_fall_precfrac.f90).
#include "support/scratch_alloc.hpp"
#include "science/physics_schemes/um/lsp_fall_precfrac.hpp"

#include <vector>

#include "science/physics_schemes/um/lsp_combine_precfrac.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"

namespace lfric::physics {

// lsp_fall_precfrac
void lsp_fall_precfrac(int points, const float* qrain, const float* qgraup, const float* rainrate,
                       const float* grauprate, const float* dhi, const float* rhor, float* precfrac_k,
                       float* precfrac_fall) {
  svec<float> qprec_k(points), qprec_fall(points);

  if (mphys_inputs_mod::l_subgrid_graupel_frac) {
    for (int i = 1; i <= points; ++i) {
      const int j = i - 1;
      qprec_k[j] = qrain[j] + qgraup[j];
      qprec_fall[j] = (rainrate[j] + grauprate[j]) * dhi[j] * rhor[j];
    }
  } else {
    for (int i = 1; i <= points; ++i) {
      const int j = i - 1;
      qprec_k[j] = qrain[j];
      qprec_fall[j] = rainrate[j] * dhi[j] * rhor[j];
    }
  }

  lsp_combine_precfrac(points, qprec_k.data(), qprec_fall.data(), precfrac_k, precfrac_fall);

  for (int i = 1; i <= points; ++i) precfrac_fall[i - 1] = precfrac_k[i - 1];
}

}  // namespace lfric::physics
