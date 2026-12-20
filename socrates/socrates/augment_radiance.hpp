// augment_radiance (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_out.hpp"
#include "physics/socrates/def_qy.hpp"
#include "physics/socrates/def_spectrum.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"

namespace lfric::physics {

void augment_radiance(strctrl& control, strspecdata& sp, stratm& atm, strbound& bound, strout& radout, int i_band, int iex, int* iex_minor_p, int n_profile, int n_layer, int n_viewing_level, int n_direction, lg l_clear, lg& l_initial, lg* l_initial_band_p, lg* l_initial_channel_p, double weight_incr, double weight_blue_incr, double weight_sub_band_incr, double* i_direct_p, double* flux_direct_incr_p, double* flux_total_incr_p, double* actinic_flux_incr_p, double* i_direct_incr_p, double* radiance_incr_p, double* photolysis_incr_p, double* flux_direct_incr_clear_p, double* flux_total_incr_clear_p, double* actinic_flux_incr_clear_p, double* k_abs_layer_p, strqy* photol_p, strsphgeo& sph, double* contrib_funci_incr_p, double* contrib_funcf_incr_p, int nd_profile, int nd_flux_profile, int nd_radiance_profile, int nd_j_profile, int nd_layer, int nd_viewing_level, int nd_direction, int nd_channel, int nd_abs, int nd_esft_term);

}  // namespace lfric::physics
