// ukca_impc_scav_dust_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_impc_scav_dust_init(int verbose);
void ukca_impc_scav_dust_dealloc();
void ukca_impc_scav_dust(int nbox, int nbudaer, double* nd_p, double* md_p, double* mdt_p, double* crain_p, double* drain_p, double* wetdp_p, double dtc, double* bud_aer_mas_p, int iextra_checks);

}  // namespace lfric::physics::uk
