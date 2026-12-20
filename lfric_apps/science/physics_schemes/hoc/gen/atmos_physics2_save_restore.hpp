// atmos_physics2_save_restore (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void ap2_init_conv_diag(int rows, int row_length, int* ntml_p, int* ntpar_p, int* nlcl_p, lg* cumulus_p, lg* l_shallow_p, lg* l_mid_level_p, double* delthvu_p, double* ql_ad_p, double* zhpar_p, double* dzh_p, double* qcl_inv_top_p, double* zlcl_p, double* zlcl_uv_p, int* conv_type_p, lg* no_cumulus_p, double* w_max_p, double* w_copy_p, lg l_cape_opt_345);

}  // namespace lfric::physics::hoc
