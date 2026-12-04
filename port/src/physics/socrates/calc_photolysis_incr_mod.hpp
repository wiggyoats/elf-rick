// calc_photolysis_incr_mod (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_qy.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

void calc_photolysis_incr(strspecdata& sp, double* photolysis_rate_incr_p, int nd_profile, int nd_flux_profile, int nd_layer, int nd_esft_term, int nd_abs, double weight_channel_incr, int i_band, lg* l_path_p, int* iex_minor_p, int i_sub, int n_layer, int n_profile, double* k_abs_layer_p, strqy* photol_p);

}  // namespace lfric::physics
