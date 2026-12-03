// evap_bcb_nodd_all-evpuda6a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void evap_bcb_nodd_all_6a(int npnts, int n_nodd, int n_wtrac, int klev, int* kterm_p, int* iccb_p, int* index1_p, lg* bwater_p, double* exner_layer_centres_p, double* p_layer_centres_p, double* p_layer_boundaries_p, double timestep, double* cca_p, double* the_p, double* qe_p, double* qse_p, double* precip_p, double* dthbydt_p, double* dqbydt_p, double* rain_p, double* snow_p, double* rain_3d_p, double* snow_3d_p, double* dt_dd_p, double* dq_dd_p, void* wtrac_p_p, void* wtrac_e_p);

}  // namespace lfric::physics
