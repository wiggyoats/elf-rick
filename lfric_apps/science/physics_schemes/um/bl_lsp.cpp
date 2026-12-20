// bl_lsp (UM boundary_layer/bl_lsp.f90).
#include "science/physics_schemes/um/bl_lsp.hpp"

#include "support/fortran.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

void bl_lsp(int n, int bl_levels, V2<double> qcf, V2<double> q, V2<double> t) {
  const double lsrcp = planet_constants_mod::lsrcp;
  for (int k = 1; k <= bl_levels; ++k) {
    for (int i = 1; i <= n; ++i) {
      q(i, k) = q(i, k) - qcf(i, k);
      if (q(i, k) < 0.0) {
        const double newqcf = fmax2(qcf(i, k) + q(i, k), 0.0);
        q(i, k) = q(i, k) + (qcf(i, k) - newqcf);
        qcf(i, k) = newqcf;
      }
      t(i, k) = t(i, k) + lsrcp * qcf(i, k);
    }
  }
}

}  // namespace lfric::physics
