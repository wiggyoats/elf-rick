// socrates_set_dimen (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_mcica.hpp"

namespace lfric::physics {

void set_dimen(strdim& dimen, strctrl& control, int n_profile, int n_layer, strmcica* mcica_data_p, int* n_channel_p, int* n_tile_p, int* n_cloud_layer_p, int* n_aer_mode_p, int* n_subcol_gen_p, int* n_direction_p, int* n_viewing_level_p, int* n_brdf_basis_fnc_p, int* n_brdf_trunc_p, int* n_profile_aerosol_prsc_p, int* n_profile_cloud_prsc_p, int* n_opt_level_aerosol_prsc_p, int* n_opt_level_cloud_prsc_p);

}  // namespace lfric::physics
