// ukca_mode_check_artefacts_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_mode_check_artefacts(int verbose, int nbox, double* nd_p, double* md_p, double* mdt_p, double* sm_p, double* aird_p, double mm_da, double dtc, double* mdtfixflag_p, double* mdtfixsink_p);
void ukca_mode_check_mdt(int nbox, int imode, double* mdt_p, double* md_p, double* nd_p, lg* mask1_p);

}  // namespace lfric::physics::uk
