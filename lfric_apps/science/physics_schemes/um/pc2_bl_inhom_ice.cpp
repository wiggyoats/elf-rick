// pc2_bl_inhom_ice (UM large_scale_cloud/pc2_bl_inhom_ice.f90).
#include "science/physics_schemes/um/pc2_bl_inhom_ice.hpp"

#include <cmath>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/modules/pc2_constants_mod.hpp"
#include "science/physics_schemes/um/modules/science_fixes_mod.hpp"

namespace lfric::physics {

void pc2_bl_inhom_ice(int n, int nlayers, V2<double> qcf_latest, V2<double> qcf_earliest, V2<double> cff_earliest,
                      V2<double> cff_latest, V2<double> cf_latest) {
  using namespace pc2_constants_mod;
  double max_in_cloud_qcf_d;
  if (science_fixes_mod::l_fix_incloud_qcf) max_in_cloud_qcf_d = max_in_cloud_qcf;
  else max_in_cloud_qcf_d = 2.0e3;

  for (int k = 1; k <= nlayers; ++k) {
    for (int i = 1; i <= n; ++i) {
      const double q4 = qcf_latest(i, k) - qcf_earliest(i, k);
      if (q4 > cloud_rounding_tol) {
        double denom = ls_bl0 * (1.0 - cff_earliest(i, k));
        if (std::fabs(denom) > 1.0e-10) {
          denom = q4 / denom;
          const double deltacff = (1.0 - cff_latest(i, k)) * denom;
          cff_latest(i, k) = cff_latest(i, k) + deltacff;
          cf_latest(i, k) = cf_latest(i, k) + deltacff;
        } else {
          cf_latest(i, k) = 1.0;
          cff_latest(i, k) = 1.0;
        }
      } else if (q4 < -cloud_rounding_tol) {
        const double incloudice = qcf_latest(i, k) / fmax2(cff_latest(i, k), 1.0e-6);
        cf_latest(i, k) = cf_latest(i, k) + q4 / fmax2(incloudice, ls_bl0);
        cff_latest(i, k) = cff_latest(i, k) + q4 / fmax2(incloudice, ls_bl0);
        if (cff_latest(i, k) > 0.0 && (qcf_latest(i, k) / cff_latest(i, k) > max_in_cloud_qcf)) {
          double temp3 = cff_latest(i, k);
          cff_latest(i, k) = qcf_latest(i, k) / max_in_cloud_qcf_d;
          temp3 = cff_latest(i, k) - temp3;
          cf_latest(i, k) = cf_latest(i, k) + temp3;
        }
      }
    }
  }
}

}  // namespace lfric::physics
