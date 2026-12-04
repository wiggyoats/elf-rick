// radiance_calc (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_aer.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_out.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

void radiance_calc(strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, strcld& cld, straer& aer, strbound& bound, strout& radout);

}  // namespace lfric::physics
