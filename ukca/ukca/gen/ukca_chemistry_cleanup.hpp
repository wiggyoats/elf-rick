// ukca_chemistry_cleanup (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_chemistry_cleanup(int row_length, int rows, int model_levels, int ntracers, double secs_per_step, double* pres_p, double* drain_p, double* crain_p, double* latitude_p, double* env_ozone3d_p, double* qcf_p, double* r_theta_levels_p, double* mass_p, double z_top_of_model, double* shno3_3d_p, double* nat_psc_p, double* tracer_p);

}  // namespace lfric::physics::uk
