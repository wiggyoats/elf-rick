// socrates_set_cld_dim (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

void set_cld_dim(strcld& cld, strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, Fa<int, 1> profile_list_a, int* n_layer_stride_p, Fa<double, 2> liq_nc_a, Fa<double, 2> ice_nc_a, Fa<double, 2> liq_conv_nc_a, Fa<double, 2> ice_conv_nc_a, Fa<double, 2> liq_dim_a, Fa<double, 2> ice_dim_a, Fa<double, 2> liq_conv_dim_a, Fa<double, 2> ice_conv_dim_a, Fa<double, 1> liq_nc_1d_a, Fa<double, 1> ice_nc_1d_a, Fa<double, 1> liq_conv_nc_1d_a, Fa<double, 1> ice_conv_nc_1d_a, Fa<double, 1> liq_dim_1d_a, Fa<double, 1> ice_dim_1d_a, Fa<double, 1> liq_conv_dim_1d_a, Fa<double, 1> ice_conv_dim_1d_a, double* liq_dim_constant_p, double* liq_conv_dim_constant_p, double* liq_dim_aparam_p, double* liq_dim_bparam_p, lg* l_invert_p, lg* l_profile_last_p, lg* l_debug_p, int* i_profile_debug_p);

}  // namespace lfric::physics
