// atmos_physics2_save_restore_mod (UM): ap2_init_conv_diag.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// ap2_init_conv_diag for rows = 1, row_length = n, L_cape_opt_345 = false.
void ap2_init_conv_diag(int n, V1<int> ntml, V1<int> ntpar, V1<int> nlcl, V1<int> cumulus, V1<int> l_shallow,
                        V1<double> delthvu, V1<double> ql_ad, V1<double> zhpar, V1<double> dzh, V1<double> qcl_inv_top,
                        V1<double> zlcl, V1<double> zlcl_uv, V1<int> conv_type, V1<double> w_max);

}  // namespace lfric::physics
