// asad_chem_flux_diags (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void asad_output_tracer(int row_length, int rows, int model_levels, int n_chem_tracers, double* all_tracers_p, int& ierr);

}  // namespace lfric::physics::uk
