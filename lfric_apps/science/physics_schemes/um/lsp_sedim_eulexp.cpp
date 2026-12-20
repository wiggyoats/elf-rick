// lsp_sedim_eulexp (UM large_scale_precipitation/lsp_sedim_eulexp.f90).
#include "science/physics_schemes/um/lsp_sedim_eulexp.hpp"

#include "casim/host/lsp_sedim_eulexp.hpp"  // the declaration CASIM uses must match

#include <cmath>

#include "support/fortran32.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

// lsp_sedim_eulexp
void lsp_sedim_eulexp(int points, float m0, const float* dhi, const float* dhir, const float* rho, const float* rhor,
                      const float* flux_fromabove, float* fallspeed_thislayer, float* mixratio_thislayer,
                      float* fallspeed_fromabove, float* total_flux_out) {
  float mixratio_fromabove, expfactor, flux_out;
  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    mixratio_fromabove = flux_fromabove[j] * dhi[j] * rhor[j];
    if (mixratio_thislayer[j] + mixratio_fromabove > m0) {
      fallspeed_thislayer[j] = (fallspeed_thislayer[j] * mixratio_thislayer[j] +
                                fallspeed_fromabove[j] * mixratio_fromabove) /
                               (mixratio_thislayer[j] + mixratio_fromabove);
    } else {
      fallspeed_thislayer[j] = zero;
    }

    if (fallspeed_thislayer[j] > zero) {
      expfactor = std::exp(-one * fallspeed_thislayer[j] * dhi[j]);
      flux_out = flux_fromabove[j] + dhir[j] *
                                         (rho[j] * mixratio_thislayer[j] - flux_fromabove[j] / fallspeed_thislayer[j]) *
                                         (one - expfactor);
      mixratio_thislayer[j] = flux_fromabove[j] * rhor[j] / fallspeed_thislayer[j] * (one - expfactor) +
                              mixratio_thislayer[j] * expfactor;
    } else {
      flux_out = zero;
      mixratio_thislayer[j] = flux_fromabove[j] * rhor[j] * dhi[j];
    }
    total_flux_out[j] = total_flux_out[j] + flux_out;
    fallspeed_fromabove[j] = fallspeed_thislayer[j];
  }
}

}  // namespace lfric::physics
