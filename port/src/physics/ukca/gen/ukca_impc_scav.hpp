// ukca_impc_scav (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_mode_imscavcoff(int verbose);
void ukca_impc_scav(int nbox, int nbudaer, double* nd_p, double* md_p, double* crain_p, double* drain_p, double* csnow_p, double* dsnow_p, double* wetdp_p, double dtc, lg l_dust_mp_slinn_impc_scav, double* bud_aer_mas_p);

}  // namespace lfric::physics::uk
