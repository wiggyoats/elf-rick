// kmkh (UM boundary_layer/kmkh.f90), ported for the lfric_atm BOMEX
// configuration (Keep_Ri_FA = except_disc_inv; model_type is lfric).
#include "science/physics_schemes/um/kmkh.hpp"

#include <stdexcept>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"

namespace lfric::physics {

void kmkh(int n, int bl_levels, BLDiag& BL_diag, V1<int> ntml, V1<int> cumulus, V1<int> ntdsc, V1<int> sml_disc_inv,
          V1<int> dsc_disc_inv, V2<double> weight_1dbl, V2<double> weight_1dbl_rho, V2<double> rhokm, V2<double> rhokh,
          V2<double> rhokmz, V2<double> rhokhz, V2<double> rhokm_top, V2<double> rhokh_top, V2<double> tke_loc) {
  using namespace bl_option_mod;
  (void)BL_diag; (void)cumulus; (void)tke_loc;
  if (Keep_Ri_FA != except_disc_inv) throw std::runtime_error("kmkh: Keep_Ri_FA option not ported");
  if (kprof_cu == off) throw std::runtime_error("kmkh: kprof_cu off not ported");

  // Keep_Ri_FA == except_disc_inv
  for (int k = 2; k <= bl_levels; ++k) {
    for (int i = 1; i <= n; ++i) {
      if ((sml_disc_inv(i) >= 1 && (k == ntml(i) + 1 || k == ntml(i) + 2)) ||
          (dsc_disc_inv(i) >= 1 && (k == ntdsc(i) + 1 || k == ntdsc(i) + 2))) {
        rhokh(i, k) = (one - weight_1dbl(i, k)) * rhokh(i, k);
        rhokm(i, k) = (one - weight_1dbl(i, k)) * rhokm(i, k);
      }
    }
  }

  for (int k = 2; k <= bl_levels; ++k) {
    for (int i = 1; i <= n; ++i) {
      rhokh(i, k) = fmax2(rhokh(i, k), weight_1dbl_rho(i, k) * (rhokhz(i, k) + rhokh_top(i, k)));
      rhokm(i, k) = fmax2(rhokm(i, k), weight_1dbl(i, k) * (rhokmz(i, k) + rhokm_top(i, k)));
    }
  }
}

}  // namespace lfric::physics
