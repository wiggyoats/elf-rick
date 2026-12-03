// dd_init-ddinit6a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void dd_init_6a(int npnts, int np_full, int n_wtrac, double* th_ud_k_p, double* q_ud_k_p, double* the_k_p, double* qe_k_p, double* qse_k_p, double* pk_p, double* exk_p, double* thdd_k_p, double* qdd_k_p, double* deltd_p, double* delqd_p, lg* bdd_start_p, int k, lg* bddi_p, lg* bdd_on_p, lg l_tracer, int ntra, double* tra_ud_k_p, double* trae_k_p, double* tradd_k_p, double* deltrad_p, void* wtrac_dd_p);

}  // namespace lfric::physics
