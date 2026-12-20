// finalise_photol_incr_mod (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

void finalise_photol_incr(strctrl& control, strspecdata& sp, stratm& atm, lg* l_path_p, int nd_flux_profile, int nd_layer, int n_profile, int n_layer, double* photolysis_div_incr_p, double* photolysis_rate_incr_p, double* actinic_flux_incr_p);

}  // namespace lfric::physics
