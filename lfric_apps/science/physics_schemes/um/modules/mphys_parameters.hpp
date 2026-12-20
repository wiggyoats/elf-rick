// Mirror of mphys_parameters (CASIM): the hydrometeor parameters used so far (c_x, d_x, fix_mu).
// ice_params is ice_params_orig (set_mphys_switches uses ice_params_kf only when l_kfsm, i.e.
// casim_moments_option == 11111; LFRic sets 22222 in um_physics_init_mod).
#pragma once

namespace lfric::physics::mphys_parameters {

struct hydro_params {
  double c_x, d_x, fix_mu;
};
// pi as in casim mphys_constants
constexpr double casim_pi = 3.14159265358979323846;
inline const hydro_params ice_params{casim_pi / 6.0 * 200.0, 3.0, 2.5};
inline const hydro_params snow_params{0.026, 2.0, 2.0};

}  // namespace lfric::physics::mphys_parameters
