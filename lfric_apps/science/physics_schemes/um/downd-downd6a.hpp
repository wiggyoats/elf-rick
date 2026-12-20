// downd-downd6a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void downd_6a(int npnts, int np_full, int k, int kct, int ntra, int n_wtrac, int nddon_a, int* iccb_p, lg l_tracer, lg* bwater_k_p, double timestep, double* the_k_p, double* the_km1_p, double* qe_k_p, double* qe_km1_p, double* qse_km1_p, double* p_km1_p, double* delpk_p, double* delpkm1_p, double* exk_p, double* exkm1_p, double* deltd_p, double* delqd_p, double* amdetk_p, double* ekm14_p, double* ekm34_p, double* flx_ud_k_p, double* cca_p, double* trae_k_p, double* trae_km1_p, double* deltrad_p, lg* bdd_start_p, lg* bddwt_k_p, lg* bddwt_km1_p, lg* bdd_on_p, double* thdd_k_p, double* qdd_k_p, double* dthbydt_k_p, double* dthbydt_km1_p, double* dqbydt_k_p, double* dqbydt_km1_p, double* rain_p, double* snow_p, double* precip_k_p, double* rain_env_p, double* snow_env_p, double* rain_dd_p, double* snow_dd_p, double* flx_dd_k_p, double* tradd_k_p, double* dtrabydt_k_p, double* dtrabydt_km1_p, void* wtrac_dd_p, void* wtrac_ev_p);

}  // namespace lfric::physics
