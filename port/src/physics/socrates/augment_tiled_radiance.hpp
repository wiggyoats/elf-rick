// augment_tiled_radiance (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_out.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

void augment_tiled_radiance(strctrl& control, strspecdata& spectrum, strout& radout, int i_band, int iex, int* iex_minor_p, int n_point_tile, int n_tile, int* list_tile_p, lg* l_initial_channel_tile_p, double weight_incr, double weight_blue_incr, double weight_sub_band_incr, double* rho_alb_p, double* flux_direct_incr_p, double* flux_down_incr_p, double* planck_flux_tile_p, double* planck_flux_air_p, int nd_flux_profile, int nd_point_tile, int nd_tile, int nd_brdf_basis_fnc, int nd_channel, int nd_abs);

}  // namespace lfric::physics
