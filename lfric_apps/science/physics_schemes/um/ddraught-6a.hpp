// ddraught-6a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void ddraught_6a(int npnts, int np_full, int k, int kct, int ntra, int n_wtrac, lg l_tracer, double* thdd_k_p, double* qdd_k_p, double* the_k_p, double* the_km1_p, double* qe_k_p, double* qe_km1_p, double* qse_km1_p, double* dthbydt_k_p, double* dthbydt_km1_p, double* dqbydt_k_p, double* dqbydt_km1_p, double* flx_dd_k_p, double* p_km1_p, double* delpk_p, double* delpkm1_p, double* exk_p, double* exkm1_p, double* deltd_p, double* delqd_p, double* amdetk_p, double* ekm14_p, double* ekm34_p, double* rain_p, double* snow_p, lg* bdd_start_p, lg* bddwt_k_p, lg* bddwt_km1_p, lg* bdd_on_p, lg* b_dd_end_p, double* deltrad_p, double* cca_p, double* ppn_mix_dd_p, double* tradd_k_p, double* trae_k_p, double* trae_km1_p, double* dtrabydt_k_p, double* dtrabydt_km1_p, void* wtrac_dd2_p);

}  // namespace lfric::physics
