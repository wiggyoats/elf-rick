// ukca_trop_hetchem (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_trop_hetchem(int nbox, int nhet, double* temp_p, double* rh_p, double* aird_p, double* pvol_p, double* wetdp_p, double* sarea_p, double* het_rates_p);

}  // namespace lfric::physics::uk
