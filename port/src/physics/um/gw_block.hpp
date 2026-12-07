// gw_block (UM gravity_wave_drag/gw_block.f90): orographic flow-blocking drag
#pragma once

namespace lfric::physics {

// gw_block_mod: gw_block. 2-D arrays are (gw_seg_size, levels) column-major (stress arrays (points, 0:levels)).
// Diagnostics that are off may be passed as nullptr.
void gw_block(int levels, int points, int gw_seg_size, double dt, const double* u, const double* v,
              const double* rho, const double* nsq, const double* ulow, const double* vlow, const double* modulow,
              const double* rho_levels, const double* theta_levels, const double* mt_high, const double* sd_orog,
              const double* slope, const double* anis, const double* mtdir, double* zb, const double* banis,
              const double* canis, double* dudt, double* dvdt, double* dtdt, double fbcd, double fcrit,
              const bool* l_drag, bool l_fb_heating, double* du_dt_wake, int points_du_dt_wake, bool du_dt_wake_on,
              double* dv_dt_wake, int points_dv_dt_wake, bool dv_dt_wake_on, double* stress_ud, bool stress_ud_on,
              int points_stress_ud, bool stress_ud_p_on, double* stress_vd, bool stress_vd_on, int points_stress_vd,
              double* stress_ud_wake, int points_stress_ud_wake, bool stress_ud_wake_on, double* stress_vd_wake,
              int points_stress_vd_wake, bool stress_vd_wake_on, double* fr_d, bool fr_d_on, int points_fr_d,
              double* bld_d, bool bld_d_on, int points_bld_d, double* bldt_d, bool bldt_d_on, int points_bldt_d,
              double* tausx_d, bool tausx_d_on, int points_tausx_d, double* tausy_d, bool tausy_d_on,
              int points_tausy_d);

}  // namespace lfric::physics
