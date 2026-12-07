// gw_setup (UM gravity_wave_drag/gw_setup.f90): orographic drag set-up (buoyancy frequency, low-level winds, SSO parameters)
#pragma once

namespace lfric::physics {

// gw_setup_mod: gw_setup. 2-D arrays are (gw_seg_size, levels) column-major, 1-based indices as in the Fortran.
void gw_setup(int levels, int points, int gw_seg_size, const double* u, const double* v, const double* rho,
              const double* theta, const double* temp, const double* q, const double* qcl, const double* qcf,
              const double* press, double* nsq, double* nsq_dry, double* nsq_unsat, double* nsq_sat, double* dzcond,
              bool* l_lapse, int* kbot, double* ulow, double* vlow, double* rholow, double* nlow, double* psilow,
              double* psi1, double* modu, const double* theta_levels, const double* sd_orog, const double* grad_xx,
              const double* grad_xy, const double* grad_yy, double* mt_high, double* slope, double* anis,
              double* banis, double* canis, double* mtdir, int* ktop, bool* l_drag, double nsigma, double* u_s_d,
              bool u_s_d_on, int points_u_s_d, double* v_s_d, bool v_s_d_on, int points_v_s_d);

}  // namespace lfric::physics
