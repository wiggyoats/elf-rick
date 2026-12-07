// gw_wave (UM gravity_wave_drag/gw_wave.f90): orographic gravity-wave drag
#pragma once

namespace lfric::physics {

// gw_wave_mod: gw_wave. 2-D arrays are (gw_seg_size, levels) column-major (stress arrays (points, 0:levels)).
// The nonhydrostatic and dynamic-beta options are not ported (they must be false); i_moist = 2 and scale_aware throw.
void gw_wave(int levels, int points, int gw_seg_size, const double* u, const double* v, const double* rho,
             const double* nsq_dry, const double* nsq_unsat, const double* nsq_sat, const double* dzcond,
             const bool* l_lapse, const int* kbot, const double* ulow, const double* vlow, const double* rholow,
             const double* psi1, const double* psilow, double* nlow, const double* modu, const int* ktop,
             const double* rho_levels, const double* theta_levels, double delta_lambda, double delta_phi,
             const double* latitude, const double* mt_high, const double* sd_orog, const double* slope,
             const double* zb, const double* banis, const double* canis, const double* orog_f1,
             const double* orog_f2, const double* orog_f3, const double* orog_amp, double* dudt, double* dvdt,
             double* dtdt, bool l_dynbeta, bool l_nonhydro, bool l_smooth, double fsat, double gsharp, bool* l_drag,
             bool l_gw_heating, double* du_dt_satn, int points_du_dt_satn, bool du_dt_satn_on,
             bool du_dt_satn_p_on, double* dv_dt_satn, int points_dv_dt_satn, bool dv_dt_satn_on,
             double* stress_ud, int points_stress_ud, bool stress_ud_on, bool stress_ud_p_on, double* stress_vd,
             int points_stress_vd, bool stress_vd_on, double* stress_ud_satn, int points_stress_ud_satn,
             bool stress_ud_satn_on, double* stress_vd_satn, int points_stress_vd_satn, bool stress_vd_satn_on,
             double* tausx_d, bool tausx_d_on, int points_tausx_d, double* tausy_d, bool tausy_d_on,
             int points_tausy_d, double* nsq_s_d, bool nsq_s_d_on, int points_nsq_s_d);

}  // namespace lfric::physics
