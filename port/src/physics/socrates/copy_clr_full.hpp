// copy_clr_full (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_control.hpp"

namespace lfric::physics {

void copy_clr_full(int n_profile, int n_layer, int n_cloud_top, strctrl& control, int n_order_phase, double* tau_clr_p, double* tau_clr_dir_p, double* omega_clr_p, double* phase_fnc_clr_p, double* tau_p, double* tau_dir_p, double* omega_p, double* phase_fnc_p, double* tau_clr_f_p, double* tau_clr_dir_f_p, double* omega_clr_f_p, double* phase_fnc_clr_f_p, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_max_order);

}  // namespace lfric::physics
