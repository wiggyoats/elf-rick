// gw_ussp_mod (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void gw_ussp(int levels, int rows, int row_length, int global_row_length, double* r_rho_levels_p, double* r_theta_levels_p, double* p_layer_boundaries_p, double* sin_theta_latitude_p, double* theta_p, double* rho_p, double* u_p, double* v_p, double* totalppn_p, double timestep, double* r_u_p, double* r_v_p, double* t_inc_p, lg l_ussp_heating, double* gwspec_eflux_p, double* gwspec_sflux_p, double* gwspec_wflux_p, double* gwspec_nflux_p, double* gwspec_ewacc_p, double* gwspec_nsacc_p, lg gwspec_eflux_on, lg gwspec_eflux_p_on, lg gwspec_sflux_on, lg gwspec_wflux_on, lg gwspec_wflux_p_on, lg gwspec_nflux_on, lg gwspec_ewacc_on, lg gwspec_ewacc_p_on, lg gwspec_nsacc_on);

}  // namespace lfric::physics
