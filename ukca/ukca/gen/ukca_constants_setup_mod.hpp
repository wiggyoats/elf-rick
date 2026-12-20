// ukca_constants_setup_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_constants_setup(int& error_code, double* const_rmol_p, double* const_tfs_p, double* const_rho_water_p, double* const_rhosea_p, double* const_lc_p, double* const_avogadro_p, double* const_boltzmann_p, double* const_rho_so4_p, std::string* error_message_p, std::string* error_routine_p);

}  // namespace lfric::physics::uk
