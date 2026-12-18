// ukca_coagwithnucl (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_coagwithnucl(int nbox, int nchemg, int nbudaer, double* nd_p, double* md_p, double* mdt_p, double* delgc_nucl_p, double dtz, double* ageterm2_p, int intraoff, int interoff, double* bud_aer_mas_p, double* kii_arr_p, double* kij_arr_p, int iextra_checks);

}  // namespace lfric::physics::uk
