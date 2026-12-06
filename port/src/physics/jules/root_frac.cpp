// root_frac (JULES jules/science/surface/root_frac_jls_mod.f90).
#include "physics/jules/root_frac.hpp"

#include <cmath>

#include "physics/fortran.hpp"

#include "physics/jules/modules/pftparm_mod.hpp"

namespace lfric::physics {

void root_frac(int ft, int nlayer, V1<double> dz, double rootd, V1<double> f_root) {
  constexpr double p = 1.0;
  double z1 = 0.0, z2 = 0.0, ztot = 0.0, ftot = 0.0;
  // z1 is only set inside the loops
  z2 = 0.0;
  ztot = 0.0;
  ftot = 0.0;

  if (pftparm::fsmc_mod[ft - 1] == 1) {
    // Linear root density down to rootd
    for (int n = 1; n <= nlayer; ++n) {
      z1 = z2;
      z2 = z2 + dz(n);
      ztot = ztot + dz(n);
      if (z1 > rootd) {
        f_root(n) = 0.0;
      } else if (z2 < rootd) {
        f_root(n) = dz(n);
      } else {
        f_root(n) = rootd - z1;
      }
    }
    ftot = fmin2(rootd, ztot);
    for (int n = 1; n <= nlayer; ++n) f_root(n) = f_root(n) / ftot;
  } else {
    // Exponential root density
    for (int n = 1; n <= nlayer; ++n) {
      z1 = z2;
      z2 = z2 + dz(n);
      ztot = ztot + dz(n);
      f_root(n) = std::exp(-(p * z1) / rootd) - std::exp(-(p * z2) / rootd);
    }
    ftot = 1.0 - std::exp(-(p * ztot) / rootd);
    for (int n = 1; n <= nlayer; ++n) f_root(n) = f_root(n) / ftot;
  }
}

}  // namespace lfric::physics
