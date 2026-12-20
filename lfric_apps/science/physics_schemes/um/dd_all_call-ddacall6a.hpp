// dd_all_call-ddacall6a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void dd_all_call_6a(int npnts, int npossdd, int klev, int nlev, int trlev, int ntra, int n_wtrac, int* kterm_p, int* iccb_p, int* icct_p, int* index1_p, lg l_tracer, lg* bwater_p, double* exner_layer_centres_p, double* exner_layer_boundaries_p, double* p_layer_centres_p, double* p_layer_boundaries_p, double* pstar_p, double* recip_pstar_p, double timestep, double* cca_p, double* thp_p, double* qp_p, double* the_p, double* qe_p, double* qse_p, double* trap_p, double* trae_p, double* flx_p, double* precip_p, double* dthbydt_p, double* dqbydt_p, double* dtrabydt_p, double* rain_p, double* snow_p, double* rain_3d_p, double* snow_3d_p, void* wtrac_p_p, void* wtrac_e_p, double* dd_flux_p, double* entrain_dwn_p, double* detrain_dwn_p, double* dt_dd_p, double* dq_dd_p);

}  // namespace lfric::physics
