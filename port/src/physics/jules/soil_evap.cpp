// soil_evap (JULES jules/science/surface/soil_evap_jls.f90).
#include "physics/jules/soil_evap.hpp"

#include <cmath>

namespace lfric::physics {

void soil_evap(int npnts, int nshyd, int surft_pts, V1<int> surft_index, int irrig_tile, V1<double> gsoil,
               V1<double> lai, V1<double> gs, V2<double> wt_ext, V1<double> fsoil) {
  for (int l = 1; l <= npnts; ++l) fsoil(l) = 0.0;

  // Fraction of the soil exposed under the canopy
  for (int j = 1; j <= surft_pts; ++j) {
    const int l = surft_index(j);
    fsoil(l) = std::exp(-0.5 * lai(l));
  }

  // Adjust the weights of the soil layers other than the top one
  for (int k = 2; k <= nshyd; ++k) {
    if (irrig_tile != 1) {
      for (int j = 1; j <= surft_pts; ++j) {
        const int l = surft_index(j);
        wt_ext(l, k) = gs(l) * wt_ext(l, k) / (gs(l) + fsoil(l) * gsoil(l));
      }
    }
  }

  // Top layer: add the soil evaporation
  if (irrig_tile != 1) {
    for (int j = 1; j <= surft_pts; ++j) {
      const int l = surft_index(j);
      wt_ext(l, 1) = (gs(l) * wt_ext(l, 1) + fsoil(l) * gsoil(l)) / (gs(l) + fsoil(l) * gsoil(l));
    }
  }

  // Conductance including the soil
  for (int j = 1; j <= surft_pts; ++j) {
    const int l = surft_index(j);
    gs(l) = gs(l) + fsoil(l) * gsoil(l);
  }
}

}  // namespace lfric::physics
