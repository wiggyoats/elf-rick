// buoy_tq (UM boundary_layer/buoy_tq.f90, the 64-bit version): buoyancy parameters.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// p is p(1:n, 0:bl_levels); t, cf_bulk and the outputs (1:n, 1:bl_levels);
// q, qcl, qcf (1:n, 0:bl_levels).
void buoy_tq(int n, int bl_levels, V2<double> p, V2<double> t, V2<double> q, V2<double> qcf, V2<double> qcl,
             V2<double> cf_bulk, V2<double> bt, V2<double> bq, V2<double> bt_cld, V2<double> bq_cld, V2<double> bt_gb,
             V2<double> bq_gb, V2<double> a_qs, V2<double> a_dqsdt, V2<double> dqsdt);

}  // namespace lfric::physics
