// socrates_set_cld (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

void set_cld(strcld& cld, strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, Fa<int, 1> profile_list_a, int* n_layer_stride_p, Fa<double, 2> cloud_frac_a, Fa<double, 2> conv_frac_a, Fa<double, 2> liq_frac_a, Fa<double, 2> ice_frac_a, Fa<double, 2> liq_conv_frac_a, Fa<double, 2> ice_conv_frac_a, Fa<double, 2> liq_mmr_a, Fa<double, 2> ice_mmr_a, Fa<double, 2> liq_conv_mmr_a, Fa<double, 2> ice_conv_mmr_a, Fa<double, 2> liq_rsd_a, Fa<double, 2> ice_rsd_a, Fa<double, 2> liq_conv_rsd_a, Fa<double, 2> ice_conv_rsd_a, Fa<double, 1> cloud_frac_1d_a, Fa<double, 1> conv_frac_1d_a, Fa<double, 1> liq_frac_1d_a, Fa<double, 1> ice_frac_1d_a, Fa<double, 1> liq_conv_frac_1d_a, Fa<double, 1> ice_conv_frac_1d_a, Fa<double, 1> liq_mmr_1d_a, Fa<double, 1> ice_mmr_1d_a, Fa<double, 1> liq_conv_mmr_1d_a, Fa<double, 1> ice_conv_mmr_1d_a, Fa<double, 1> liq_rsd_1d_a, Fa<double, 1> ice_rsd_1d_a, Fa<double, 1> liq_conv_rsd_1d_a, Fa<double, 1> ice_conv_rsd_1d_a, double* cloud_vertical_decorr_p, double* conv_vertical_decorr_p, double* cloud_horizontal_rsd_p, lg* l_invert_p, lg* l_profile_last_p, lg* l_debug_p, int* i_profile_debug_p);

}  // namespace lfric::physics
