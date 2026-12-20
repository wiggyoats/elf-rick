// gammaf (UM large_scale_precipitation/gammaf-lspcon3c.f90), real64 version.
#include "science/physics_schemes/um/gammaf-lspcon3c.hpp"

#include <cmath>

namespace lfric::physics {

void gammaf(double y, double& gam) {
  double gg = 1.0;
  int m = int(std::floor(y));
  double x = y - m;
  if (m > 1) {
    for (int i = 1; i <= m - 1; ++i) {
      double g = y - i;
      gg = gg * g;
    }
  } else if (m < 1) {
    for (int i = m; i <= 0; ++i) {
      double g = y - i;
      gg = gg / g;
    }
  }
  double pare = -0.5748646 * x + 0.9512363 * x * x - 0.6998588 * x * x * x + 0.4245549 * x * x * x * x -
                0.1010678 * x * x * x * x * x + 1.0;
  gam = pare * gg;
}

}  // namespace lfric::physics
