// ukca_dcoff_par_av_k (UKCA)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_dcoff_par_av_k(int nbox, int k, double* dp_p, double sigma, double* t_p, double* dvisc_p, double* mfpa_p, double* dcoff_par_av_k_p);

}  // namespace lfric::physics::uk
