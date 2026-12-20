// mym_ex_flux_uv (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/mym_ex_flux_uv.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "jules/modules/jules_surface_mod.hpp"

namespace lfric::physics::hoc {

// mym_ex_flux_uv (mym_ex_flux_uv.f90 lines 36-148)
void mym_ex_flux_uv(array_dims& dimsi, array_dims& dimsi_s, array_dims& dimso, int bl_levels, double* rdz_u_v_p, double* rhokm_u_v_p, double* rhogamuv_uv_p, double* u_v_p, double* tau_xy_fd_uv_p, double* tau_x_y_p, double* tau_grad_p, double* tau_count_grad_p) {
  using jules_surface_mod::formdrag;
  using jules_surface_mod::explicit_stress;
  V3<double> rdz_u_v{rdz_u_v_p, dimsi.i_start, (dimsi.i_end) - (dimsi.i_start) + 1, dimsi.j_start, (dimsi.j_end) - (dimsi.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> rhokm_u_v{rhokm_u_v_p, dimsi.i_start, (dimsi.i_end) - (dimsi.i_start) + 1, dimsi.j_start, (dimsi.j_end) - (dimsi.j_start) + 1, 1, (bl_levels)};
  V3<double> rhogamuv_uv{rhogamuv_uv_p, dimsi.i_start, (dimsi.i_end) - (dimsi.i_start) + 1, dimsi.j_start, (dimsi.j_end) - (dimsi.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> u_v{u_v_p, dimsi_s.i_start, (dimsi_s.i_end) - (dimsi_s.i_start) + 1, dimsi_s.j_start, (dimsi_s.j_end) - (dimsi_s.j_start) + 1, 1, (bl_levels)};
  V3<double> tau_xy_fd_uv{tau_xy_fd_uv_p, dimsi.i_start, (dimsi.i_end) - (dimsi.i_start) + 1, dimsi.j_start, (dimsi.j_end) - (dimsi.j_start) + 1, 1, (bl_levels)};
  V3<double> tau_x_y{tau_x_y_p, dimso.i_start, (dimso.i_end) - (dimso.i_start) + 1, dimso.j_start, (dimso.j_end) - (dimso.j_start) + 1, 1, (bl_levels)};
  V3<double> tau_grad{tau_grad_p, dimso.i_start, (dimso.i_end) - (dimso.i_start) + 1, dimso.j_start, (dimso.j_end) - (dimso.j_start) + 1, 1, (bl_levels)};
  V3<double> tau_count_grad{tau_count_grad_p, dimso.i_start, (dimso.i_end) - (dimso.i_start) + 1, dimso.j_start, (dimso.j_end) - (dimso.j_start) + 1, 1, (bl_levels)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "MYM_EX_FLUX_UV";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  k = 1;
  { const int _e1 = dimso.j_end;
  for (j = dimso.j_start; j <= _e1; ++j) {
    { const int _e2 = dimso.i_end;
    for (i = dimso.i_start; i <= _e2; ++i) {
      tau_grad(i, j, k) = 0.0;
      tau_count_grad(i, j, k) = 0.0;
    } }
  } }
  { const int _e3 = bl_levels;
  for (k = 2; k <= _e3; ++k) {
    { const int _e4 = dimso.j_end;
    for (j = dimso.j_start; j <= _e4; ++j) {
      { const int _e5 = dimso.i_end;
      for (i = dimso.i_start; i <= _e5; ++i) {
        tau_grad(i, j, k) = ((rhokm_u_v(i, j, k) * ((u_v(i, j, k) - u_v(i, j, (k - 1))))) * rdz_u_v(i, j, k));
        tau_count_grad(i, j, k) = rhogamuv_uv(i, j, k);
        tau_x_y(i, j, k) = (tau_grad(i, j, k) + tau_count_grad(i, j, k));
      } }
    } }
  } }
  if ((formdrag == explicit_stress)) {
    { const int _e6 = bl_levels;
    for (k = 2; k <= _e6; ++k) {
      { const int _e7 = dimso.j_end;
      for (j = dimso.j_start; j <= _e7; ++j) {
        { const int _e8 = dimso.i_end;
        for (i = dimso.i_start; i <= _e8; ++i) {
          tau_x_y(i, j, k) = (tau_x_y(i, j, k) + tau_xy_fd_uv(i, j, k));
        } }
      } }
    } }
  }
  return;
}

}  // namespace lfric::physics::hoc
