// update_par_radius (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void update_par_radius(int n_points, float* det_mass_d_p, float* prev_temperature_p, float* next_temperature_p, float* prev_q_vap_p, float* next_q_vap_p, float* prev_pressure_p, float* next_pressure_p, float* prev_massflux_d_p, float* next_massflux_d_p, float* prev_radius_p, float* next_radius_p);

}  // namespace lfric::physics::cm
