// layer_dd-layerd6a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void layer_dd_6a(int npnts, int k, int kct, double* the_k_p, double* the_km1_p, double* flx_strt_p, double* p_layer_centres_p, double* p_layer_boundaries_p, double* exner_layer_centres_p, double* exner_km12_p, double* pstar_p, double* pk_p, double* pkm1_p, double* delpk_p, double* delpkm1_p, double* exk_p, double* exkm1_p, double* amdetk_p, double* ekm14_p, double* ekm34_p, int* kmin_p, lg* bddi_p, double* recip_pstar_p);

}  // namespace lfric::physics
