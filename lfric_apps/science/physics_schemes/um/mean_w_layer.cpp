// mean_w_layer (UM convection/mean_w_layer.f90).
#include "science/physics_schemes/um/mean_w_layer.hpp"

#include "science/physics_schemes/um/modules/bl_option_mod.hpp"

namespace lfric::physics {

void mean_w_layer(int nunstable, int model_levels, V1<int> k_start, V1<int> index_i, V1<int> index_j, double depth,
                  V2<double> z_full_c, V2<double> z_half_c, V3<double> w, V2<double> dmass_theta, V1<double> w_avg) {
  using bl_option_mod::zero;
  for (int ii = 1; ii <= nunstable; ++ii) {
    w_avg(ii) = zero;
    double mass = zero;
    const int i = index_i(ii);
    const int j = index_j(ii);
    for (int k = 1; k <= model_levels - 1; ++k) {
      if (k >= k_start(ii) && z_full_c(ii, k) <= (z_half_c(ii, k_start(ii) + 1) + depth)) {
        mass = mass + dmass_theta(ii, k);
        w_avg(ii) = w_avg(ii) + w(i, j, k) * dmass_theta(ii, k);
      }
    }
    if (mass > zero) w_avg(ii) = w_avg(ii) / mass;
  }
}

}  // namespace lfric::physics
