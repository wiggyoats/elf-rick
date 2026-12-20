// ukca_cloudproc (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_cloudproc(int nbox, int nbudaer, double* nd_p, double* md_p, double* mdt_p, double* drydp_p, double* lowcloud_p, double* vfac_p, double act, int iactmethod, double* bud_aer_mas_p);

}  // namespace lfric::physics::uk
