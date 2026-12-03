// mix_ipert_mod-6a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void mix_ipert_6a(int npnts, int nlev, int nbl, int n_wtrac, int* ntml_p, double* p_layer_boundaries_p, double* exner_layer_centres_p, double* dthbydt_p, double* dqbydt_p, void* wtrac_e_p, double* flx_init_p, double* thpert_p, double* qpert_p, void* wtrac_p_p);

}  // namespace lfric::physics
