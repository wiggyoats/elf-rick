// dd_env-ddenv6a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void dd_env_6a(int npnts, int np_full, int ntra, int n_wtrac, lg l_tracer, lg* b_dd_end_p, lg* bdd_start_p, lg* bdd_on_p, double* thdd_k_p, double* thdd_km1_p, double* qdd_k_p, double* qdd_km1_p, double* the_k_p, double* the_km1_p, double* qe_k_p, double* qe_km1_p, double* flx_dd_k_p, double* flx_dd_km1_p, double* delpk_p, double* delpkm1_p, double* deltd_p, double* delqd_p, double* amdetk_p, double* ekm14_p, double* tradd_k_p, double* tradd_km1_p, double* trae_k_p, double* trae_km1_p, double* deltrad_p, double* qdd_km1_wtrac_p, double* dthbydt_k_p, double* dthbydt_km1_p, double* dqbydt_k_p, double* dqbydt_km1_p, double* dtrabydt_k_p, double* dtrabydt_km1_p, void* wtrac_dd2_p);

}  // namespace lfric::physics
