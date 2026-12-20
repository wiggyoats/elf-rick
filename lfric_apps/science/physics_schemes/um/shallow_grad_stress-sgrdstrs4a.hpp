// shallow_grad_stress-sgrdstrs4a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void shallow_grad_stress(int npnts, int n_cumulus, int nterm, int nlevs, int* cu_ind_p, int* nlcl_p, int* ntop_p, double* mb_p, double* wsc_p, double* wstr_p, double* zcld_p, double* plcl_p, double* ptop_p, double* p_p, double* phalf_p, double* rho_p, double* ue_p, double* ve_p, double timestep, double* weight_param_p, double* uw_p, double* vw_p);

}  // namespace lfric::physics
