// socrates_set_bound (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

void set_bound(strbound& bound, strctrl& control, strdim& dimen, strspecdata& spectrum, int n_profile, Fa<int, 1> profile_list_a, int* n_tile_p, Fa<double, 1> t_ground_a, Fa<double, 2> flux_ground_a, Fa<double, 1> flux_ground_1d_a, Fa<double, 1> cos_zenith_angle_a, Fa<double, 1> solar_irrad_a, Fa<double, 1> orog_corr_a, lg* l_grey_albedo_p, double* grey_albedo_p, Fa<double, 2> albedo_diff_a, Fa<double, 2> albedo_dir_a, Fa<double, 1> albedo_diff_1d_a, Fa<double, 1> albedo_dir_1d_a, Fa<double, 2> frac_tile_a, Fa<double, 2> t_tile_a, Fa<double, 3> flux_tile_a, Fa<double, 3> albedo_diff_tile_a, Fa<double, 3> albedo_dir_tile_a, Fa<double, 1> frac_tile_1d_a, Fa<double, 1> t_tile_1d_a, Fa<double, 1> flux_tile_1d_a, Fa<double, 1> albedo_diff_tile_1d_a, Fa<double, 1> albedo_dir_tile_1d_a, lg* l_profile_last_p, lg* l_debug_p, int* i_profile_debug_p);

}  // namespace lfric::physics
