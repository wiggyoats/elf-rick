// socrates_cloud_level_diag (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"

namespace lfric::physics {

void cloud_level_diag(strctrl& control, strdim& dimen, stratm& atm, strcld& cld, lg l_all_temps, Fa<int, 1> list_a, Fa<double, 1> weighted_diag_a, Fa<double, 1> sum_weight_diag_a);

}  // namespace lfric::physics
