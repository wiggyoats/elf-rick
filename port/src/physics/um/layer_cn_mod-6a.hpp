// layer_cn_mod-6a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void layer_cn_6a(int k, int npnts, int nlev, int* ntml_p, int* ntpar_p, int* start_lev_p, double* exner_layer_centres_p, double* p_layer_boundaries_p, double* p_layer_centres_p, double* z_rho_p, double* conv_prog_precip_p, double* recip_pstar_p, double* entrain_coef_p, double* rhum_p, double* ccp_strength_p, double* zk_p, double* zkp12_p, double* zkp1_p, double* wsc_o_mb_p, double* qsat_lcl_p, double* w_max_p, int conv_indicator, lg* bconv_p, double* pk_p, double* pkp1_p, double* exk_p, double* exkp1_p, double* delpk_p, double* delpkp12_p, double* delpkp1_p, double* delp_uv_k_p, double* delp_uv_kp1_p, double* ekp14_p, double* ekp34_p, double* amdetk_p);

}  // namespace lfric::physics
