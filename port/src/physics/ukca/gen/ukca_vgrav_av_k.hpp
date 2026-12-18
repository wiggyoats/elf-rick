// ukca_vgrav_av_k (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_vgrav_av_k(int nbox, int k, double* dp_p, double sigma, double* dvisc_p, double* mfpa_p, double* rhop_p, double* vgrav_av_p);

}  // namespace lfric::physics::uk
