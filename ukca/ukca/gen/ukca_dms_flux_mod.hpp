// ukca_dms_flux_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_dms_flux(int row_length, int rows, double* wind_10m_p, double* tstar_p, double* land_fract_p, double* dms_conc_p, int i_dms_flux, double* f_dms_p);

}  // namespace lfric::physics::uk
