// shallow_base_stress-shbsstrs4a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void shallow_base_stress(int np_field, int npnts, int n_cumulus, int nlevs, int nterm, int* cu_ind_p, int* cu_full_p, int* nlcl_p, int* ntop_p, double* mb_p, double* wsc_p, double* zlcl_p, double* uw0_p, double* vw0_p, double* plcl_p, double* ptop_p, double* ue_p, double* ve_p, double* phalf_p, double* p_p, double* rho_p, double timestep, double* weight_param_p, double* uw_p, double* vw_p, double* uw_shall_p, double* vw_shall_p);

}  // namespace lfric::physics
