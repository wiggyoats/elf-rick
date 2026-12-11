// ukca_volume_mode (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_volume_mode(glomap_variables_type& glomap_variables_local, int nbox, double* nd_p, double* md_p, double* mdt_p, double* rh_p, double* dvol_p, double* drydp_p, double* t_p, double* pmid_p, double* s_p, double* mdwat_p, double* wvol_p, double* wetdp_p, double* rhopar_p, double* pvol_p, double* pvol_wat_p);

}  // namespace lfric::physics::uk
