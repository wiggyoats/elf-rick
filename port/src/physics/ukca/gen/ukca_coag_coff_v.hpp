// ukca_coag_coff_v (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_coag_coff_v(int nv, lg* mask_p, double* ri_p, double* rj_p, double* vi_p, double* vj_p, double* rhoi_p, double* rhoj_p, double* mfpa_p, double* dvisc_p, double* t_p, double* kij_p, int coag_on, int icoag);

}  // namespace lfric::physics::uk
