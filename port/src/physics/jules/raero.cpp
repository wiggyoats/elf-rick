// raero (JULES jules/science/surface/raero_jls.f90).
#include "physics/jules/raero.hpp"

#include <cmath>

#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/theta_field_sizes_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

void raero(int /*land_pts*/, V1<int> land_index, int veg_pts, V1<int> veg_index, V2<double> rib, V2<double> wind,
           V1<double> z0h, V1<double> z0m, V2<double> z1, V1<double> ra) {
  const double karman = planet_constants_mod::vkman;
  const double ah = jules_surface_mod::ah, cz = jules_surface_mod::cz;
  const int t_i_length = theta_field_sizes::t_i_length;

  for (int k = 1; k <= veg_pts; ++k) {
    const int l = veg_index(k);
    const int j = (land_index(l) - 1) / t_i_length + 1;
    const int i = land_index(l) - (j - 1) * t_i_length;

    // Neutral drag coefficient
    const double zetam = std::log((z1(i, j) + z0m(l)) / z0m(l));
    const double zetah = std::log((z1(i, j) + z0m(l)) / z0h(l));
    const double chn = (karman * karman) / (zetah * zetam);

    const double bh = ah * chn * cz * std::sqrt(z1(i, j) / z0h(l));

    // Stability factor
    double fh;
    if (rib(i, j) >= 0.0) {
      fh = 1.0 / (1 + ah * rib(i, j));
    } else {
      fh = 1 - ah * rib(i, j) / (1 + bh * std::sqrt(-rib(i, j)));
    }

    ra(l) = 1.0 / (fh * chn * wind(i, j));
  }
}

}  // namespace lfric::physics
