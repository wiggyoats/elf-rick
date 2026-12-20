// inter_k (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void inter_k(int n_profile, int n_layer, int* n_band_absorb_p, int* mix_gas_band_p, int n_mix_gas, int* index_mix_gas_p, int i_band_esft, int i_band, int n_continuum, double* k_continuum_p, lg l_continuum, int* index_continuum_p, double* k_h2oc_p, double* fac00_p, double* fac01_p, double* fac10_p, double* fac11_p, double* fac00c_p, double* fac01c_p, double* fac10c_p, double* fac11c_p, double* facc00_p, double* facc01_p, int* jp_p, int* jph2oc_p, int* jt_p, int* jtt_p, int* jto2c_p, int* jtswo3_p, double* k_esft_p, double* k_mix_gas_p, double f_mix, double* gas_mix_ratio_p, double* gas_mix_amt_p, double* k_esft_layer_p, double* k_mix_gas_layer_p, double* k_contm_layer_p, int nd_profile, int nd_layer, int nd_band, int nd_species, int nd_continuum, int nd_esft_term, int nd_mix, int nd_tmp, int nd_pre, int nd_band_mix_gas);

}  // namespace lfric::physics
