// ukca_ageing (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_ageing(int nbox, int nchemg, int nbudaer, double* nd_p, double* md_p, double* mdt_p, double* ageterm1_p, double* ageterm2_p, double* wetdp_p, double* bud_aer_mas_p);

}  // namespace lfric::physics::uk
