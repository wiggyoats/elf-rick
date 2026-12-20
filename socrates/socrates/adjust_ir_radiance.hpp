// adjust_ir_radiance (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_out.hpp"
#include "physics/socrates/def_planck.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

void adjust_ir_radiance(strctrl& control, strspecdata& spectrum, stratm& atm, strout& radout, strplanck& planck, int i_band, lg l_clear);

}  // namespace lfric::physics
