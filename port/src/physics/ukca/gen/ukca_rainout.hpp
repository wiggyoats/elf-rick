// ukca_rainout (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_rainout(int nbox, int nbudaer, double* nd_p, double* md_p, double* mdt_p, double* fconv_conv_p, double* crain_p, double* crain_up_p, double* clwc_p, double* clf_p, double* autoconv1d_p, double* t_p, double dtc, double* bud_aer_mas_p, int inucscav, lg lcvrainout, double* wetdp_p);

}  // namespace lfric::physics::uk
