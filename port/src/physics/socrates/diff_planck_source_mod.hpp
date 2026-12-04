// diff_planck_source_mod (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_planck.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

void diff_planck_source(strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, strbound& bound, int i_band, int* i_rad_layer_p, double* frac_rad_layer_p, strplanck& planck);

}  // namespace lfric::physics
