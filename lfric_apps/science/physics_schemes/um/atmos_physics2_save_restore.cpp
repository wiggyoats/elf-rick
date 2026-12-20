// atmos_physics2_save_restore_mod (UM): ap2_init_conv_diag.
#include "science/physics_schemes/um/atmos_physics2_save_restore.hpp"

#include <stdexcept>

#include "science/physics_schemes/um/modules/bl_option_mod.hpp"

namespace lfric::physics {

void ap2_init_conv_diag(int n, V1<int> ntml, V1<int> ntpar, V1<int> nlcl, V1<int> cumulus, V1<int> l_shallow,
                        V1<double> delthvu, V1<double> ql_ad, V1<double> zhpar, V1<double> dzh, V1<double> qcl_inv_top,
                        V1<double> zlcl, V1<double> zlcl_uv, V1<int> conv_type, V1<double> w_max) {
  using bl_option_mod::zero;
  for (int i = 1; i <= n; ++i) {
    ntml(i) = 1;
    ntpar(i) = 1;
    nlcl(i) = 1;
    cumulus(i) = 0;
    l_shallow(i) = 0;
    conv_type(i) = 0;
    delthvu(i) = zero;
    ql_ad(i) = zero;
    zhpar(i) = zero;
    dzh(i) = zero;
    qcl_inv_top(i) = zero;
    zlcl(i) = zero;
    zlcl_uv(i) = zero;
    w_max(i) = zero;
  }
}

}  // namespace lfric::physics
