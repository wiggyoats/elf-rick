// rebin_esft_terms (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void rebin_esft_terms(int i_band_esft_mix, int n_esft_red, int i_profile, int i_layer, double* w_esft_target_p, double* glim_target_p, double* k_esft_layer_mix_p, double* w_esft_mix_p, double* k_esft_layer_mix_red_p, double* glim_mix_red_p, int nd_profile, int nd_layer, int nd_esft_max);

}  // namespace lfric::physics
