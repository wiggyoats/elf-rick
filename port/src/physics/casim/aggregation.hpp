// Port of CASIM aggregation.f90 (module aggregation): rain self-collection (racr) and ice/snow/graupel aggregation.
#pragma once
#include "physics/casim/casim_common.hpp"
#include "physics/casim/mphys_parameters.hpp"  // hydro_params

namespace lfric::physics::casim {

// racr (aggregation.f90)
void racr(int ixy_inner, double dt, V2<double> qfields, V2<process_rate> procs);

// ice_aggregation (aggregation.f90)
void ice_aggregation(int ixy_inner, double dt, int nz, V1<lg> l_Tcold, const hydro_params& params,
                     V2<double> qfields, V2<process_rate> procs);

}  // namespace lfric::physics::casim
