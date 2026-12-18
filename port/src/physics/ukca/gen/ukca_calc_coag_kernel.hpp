// ukca_calc_coag_kernel (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_calc_coag_kernel(int nbox, double* kii_arr_p, double* kij_arr_p, double* drydp_p, double* dvol_p, double* wetdp_p, double* wvol_p, double* rhopar_p, double* mfpa_p, double* dvisc_p, double* t_p, int coag_on, int icoag);

}  // namespace lfric::physics::uk
