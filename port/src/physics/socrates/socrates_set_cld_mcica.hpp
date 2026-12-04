// socrates_set_cld_mcica (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_mcica.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

void set_cld_mcica(strcld& cld, strmcica& mcica_data, strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, Fa<int, 1> profile_list_a, Fa<int, 1> rand_seed_a);

}  // namespace lfric::physics
