// ukca_binapara_mod (UKCA)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_binapara(int nbox, double* t_in_p, double* rh_in_p, double* h2so4_in_p, double* jveh_p, double* rc_p);

}  // namespace lfric::physics::uk
