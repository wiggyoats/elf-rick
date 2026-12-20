// ses_rescale_contm (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void ses_rescale_contm(int nd_profile, int nd_layer, int i_continuum, int n_profile, int n_layer, double* p_p, double* t_p, double* gas_mix_ratio_p, double* amount_continuum_p);

}  // namespace lfric::physics
