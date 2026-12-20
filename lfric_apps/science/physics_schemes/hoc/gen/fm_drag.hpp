// fm_drag (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void fm_drag(int land_pts, int* land_index_p, int bl_levels, double* u_p_p, double* v_p_p, double* tl_p, double* qw_p, double* bt_gb_p, double* bq_gb_p, double* rho_wet_tq_p, double* z_uv_p, double* z_tq_p, double* z0m_p, double* zh_p, double* rib_surf_p, double* sil_orog_land_p, double* tau_fd_x_p, double* tau_fd_y_p);

}  // namespace lfric::physics::hoc
