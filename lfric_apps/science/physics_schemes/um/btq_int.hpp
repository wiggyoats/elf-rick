// btq_int (UM boundary_layer/btq_int.f90): interpolates the buoyancy parameters to rho levels.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void btq_int(int n, int bl_levels, V2<double> z_tq, V2<double> z_uv, V2<double> bq, V2<double> bt, V2<double> bq_cld,
             V2<double> bt_cld, V2<double> a_qs, V2<double> a_dqsdt, V2<double> bqm, V2<double> btm,
             V2<double> bqm_cld, V2<double> btm_cld, V2<double> a_qsm, V2<double> a_dqsdtm);

}  // namespace lfric::physics
