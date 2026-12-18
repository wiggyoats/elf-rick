// ukca_ddepaer_incl_sedi_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_ddepaer_incl_sedi(int nbox, int nbudaer, double* nd_p, double* md_p, double* mdt_p, double* rhopar_p, double* znot_p, double dtc, double* wetdp_p, double* ustr_p, double* pmid_p, double* pupper_p, double* plower_p, double* t_p, double* surtp_p, double* rhoa_p, double* mfpa_p, double* dvisc_p, double* bud_aer_mas_p, int* jlabove_p, int* ilscat_p, int sedi_on, double* sm_p);

}  // namespace lfric::physics::uk
