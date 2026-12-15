// settab_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void settab(double* alt_p, double* altc_p, double* do2c_p, double* do3c_p, double* tempc_p, double* drsc_p, double* tabs_p, double* tabang_p, double albedo, lg lscat, double* tspo2_p, double* scs_p, double* ao2_p, double* ao2sr_p, double* ao3_p, double* dalt_p);

}  // namespace lfric::physics::uk
