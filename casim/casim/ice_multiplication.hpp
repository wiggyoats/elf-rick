// ice_multiplication (ice_multiplication.f90): Hallet-Mossop, droplet shattering, ice-ice collision.
#pragma once
#include "physics/casim/casim_common.hpp"

namespace lfric::physics::casim {

void hallet_mossop(int ixy_inner, double dt, int nz, V2<double> cffields, V2<process_rate> procs);
void droplet_shattering(int ixy_inner, double dt, int nz, V2<double> cffields, V2<double> qfields,
                        V2<process_rate> procs);
void ice_collision(int ixy_inner, double dt, int nz, V2<double> cffields, V2<process_rate> procs);

}  // namespace lfric::physics::casim
