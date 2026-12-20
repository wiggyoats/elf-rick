// radiance_calc (SOCRATES)
#pragma once

#include <string>

#include "socrates/fio.hpp"
#include "socrates/def_aer.hpp"
#include "socrates/def_atm.hpp"
#include "socrates/def_bound.hpp"
#include "socrates/def_cld.hpp"
#include "socrates/def_control.hpp"
#include "socrates/def_dimen.hpp"
#include "socrates/def_out.hpp"
#include "socrates/def_spectrum.hpp"

namespace lfric::physics {

void radiance_calc(strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, strcld& cld, straer& aer, strbound& bound, strout& radout);

}  // namespace lfric::physics
