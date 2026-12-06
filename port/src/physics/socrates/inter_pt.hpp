// inter_pt (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void inter_pt(int nd_profile, int nd_layer, int n_profile, int n_layer, double* gas_mix_ratio_p, double* p_p, double* t_p, double* fac00_p, double* fac01_p, double* fac10_p, double* fac11_p, double* fac00c_p, double* fac01c_p, double* fac10c_p, double* fac11c_p, double* facc00_p, double* facc01_p, int* jp_p, int* jph2oc_p, int* jt_p, int* jtt_p, int* jto2c_p, int* jtswo3_p);

}  // namespace lfric::physics
