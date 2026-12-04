// socrates_set_diag (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/socrates_def_diag.hpp"
#include "physics/socrates/def_aer.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_mcica.hpp"
#include "physics/socrates/def_out.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

void set_diag(strdiag& diag, strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, strcld& cld, strmcica& mcica_data, straer& aer, strbound& bound, strout& radout, strout& radout_clean, int n_profile, int n_layer, Fa<int, 1> profile_list_a, int* n_layer_stride_p, int* n_tile_p, Fa<double, 2> layer_heat_capacity_a, Fa<double, 1> layer_heat_capacity_1d_a, lg* l_invert_p, lg* l_profile_last_p);

}  // namespace lfric::physics
