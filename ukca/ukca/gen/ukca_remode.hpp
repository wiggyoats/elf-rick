// ukca_remode (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_remode(int nbox, int nbudaer, double* nd_p, double* md_p, double* mdt_p, double* drydp_p, int imerge, double* bud_aer_mas_p, int* n_merge_1d_p, double* pmid_p);

}  // namespace lfric::physics::uk
