// augment_channel_mod (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_out.hpp"
#include "physics/socrates/def_spectrum.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"

namespace lfric::physics {

void augment_channel(strctrl& control, strspecdata& sp, strbound& bound, strout& radout, lg* l_initial_channel_p, lg l_clear, int i_channel, int n_profile, int n_layer, int n_viewing_level, int n_direction, double weight_channel_incr, double* flux_direct_incr_p, double* flux_total_incr_p, double* actinic_flux_incr_p, double* photolysis_div_incr_p, double* photolysis_rate_incr_p, double* radiance_incr_p, double* photolysis_incr_p, double* flux_direct_incr_clear_p, double* flux_total_incr_clear_p, double* actinic_flux_incr_clear_p, strsphgeo& sph, double* contrib_funci_incr_p, double* contrib_funcf_incr_p, int nd_flux_profile, int nd_radiance_profile, int nd_j_profile, int nd_layer, int nd_viewing_level, int nd_direction, int nd_channel);

}  // namespace lfric::physics
