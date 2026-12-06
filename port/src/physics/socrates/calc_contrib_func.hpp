// calc_contrib_func (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_ss_prop.hpp"

namespace lfric::physics {

void calc_contrib_func(int n_profile, int n_layer, int n_cloud_top, double* plev_p, double* planck_flux_band_p, str_ss_prop& ss_prop, double* contrib_funci_part_p, double* contrib_funcf_part_p, int nd_profile, int nd_layer);

}  // namespace lfric::physics
