// interp_virt_temp (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void interp_virt_temp(int* lb_hf_p, int* ub_hf_p, double* height_full_p, int* lb_hh_p, int* ub_hh_p, double* height_half_p, int* lb_pf_p, int* ub_pf_p, double* pressure_full_p, int* lb_ph_p, int* ub_ph_p, double* pressure_half_p, double* virt_temp_full_p, double* virt_temp_half_p);

}  // namespace lfric::physics::cm
