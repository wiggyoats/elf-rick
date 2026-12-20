// socrates_cloud_ext_diag (SOCRATES)
#pragma once

#include <string>

#include "socrates/fio.hpp"
#include "socrates/def_atm.hpp"
#include "socrates/def_cld.hpp"
#include "socrates/def_control.hpp"
#include "socrates/def_dimen.hpp"
#include "socrates/def_spectrum.hpp"

namespace lfric::physics {

void cloud_ext_diag(Fa<double, 2> cloud_solar_extinction_a, strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, strcld& cld, Fa<int, 1> list_a, int layer_offset, lg l_last);

}  // namespace lfric::physics
