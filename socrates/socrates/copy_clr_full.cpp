// copy_clr_full (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/copy_clr_full.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/def_control.hpp"

namespace lfric::physics {

// copy_clr_full (copy_clr_full.f90 lines 31-176)
void copy_clr_full(int n_profile, int n_layer, int n_cloud_top, strctrl& control, int n_order_phase, double* tau_clr_p, double* tau_clr_dir_p, double* omega_clr_p, double* phase_fnc_clr_p, double* tau_p, double* tau_dir_p, double* omega_p, double* phase_fnc_p, double* tau_clr_f_p, double* tau_clr_dir_f_p, double* omega_clr_f_p, double* phase_fnc_clr_f_p, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_max_order) {
  using rad_pcf::ip_direct_noscaling;
  using rad_pcf::ip_direct_csr_scaling;
  Fa<double, 2> tau_clr(tau_clr_p, 1, nd_profile, 1, nd_layer_clr);
  Fa<double, 2> tau_clr_dir(tau_clr_dir_p, 1, nd_profile, 1, nd_layer_clr);
  Fa<double, 2> omega_clr(omega_clr_p, 1, nd_profile, 1, nd_layer_clr);
  Fa<double, 3> phase_fnc_clr(phase_fnc_clr_p, 1, nd_profile, 1, nd_layer_clr, 1, nd_max_order);
  Fa<double, 2> tau(tau_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 2> tau_dir(tau_dir_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 2> omega(omega_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 3> phase_fnc(phase_fnc_p, 1, nd_profile, id_ct, nd_layer, 1, nd_max_order);
  Fa<double, 2> tau_clr_f(tau_clr_f_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> tau_clr_dir_f(tau_clr_dir_f_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> omega_clr_f(omega_clr_f_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 3> phase_fnc_clr_f(phase_fnc_clr_f_p, 1, nd_profile, 1, nd_layer, 1, nd_max_order);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "COPY_CLR_FULL";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = (n_cloud_top - 1);
  for (i = 1; i <= _e1; ++i) {
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      tau_clr_f(l, i) = tau_clr(l, i);
      omega_clr_f(l, i) = omega_clr(l, i);
      phase_fnc_clr_f(l, i, 1) = phase_fnc_clr(l, i, 1);
    } }
    { const int _e3 = n_order_phase;
    for (k = 2; k <= _e3; ++k) {
      { const int _e4 = n_profile;
      for (l = 1; l <= _e4; ++l) {
        phase_fnc_clr_f(l, i, k) = phase_fnc_clr(l, i, k);
      } }
    } }
  } }
  { const int _e5 = n_layer;
  for (i = n_cloud_top; i <= _e5; ++i) {
    { const int _e6 = n_profile;
    for (l = 1; l <= _e6; ++l) {
      tau_clr_f(l, i) = tau(l, i);
      omega_clr_f(l, i) = omega(l, i);
      phase_fnc_clr_f(l, i, 1) = phase_fnc(l, i, 1);
    } }
    { const int _e7 = n_order_phase;
    for (k = 2; k <= _e7; ++k) {
      { const int _e8 = n_profile;
      for (l = 1; l <= _e8; ++l) {
        phase_fnc_clr_f(l, i, k) = phase_fnc(l, i, k);
      } }
    } }
  } }
  if (((control.i_direct_tau == ip_direct_noscaling) || (control.i_direct_tau == ip_direct_csr_scaling))) {
    { const int _e9 = (n_cloud_top - 1);
    for (i = 1; i <= _e9; ++i) {
      { const int _e10 = n_profile;
      for (l = 1; l <= _e10; ++l) {
        tau_clr_dir_f(l, i) = tau_clr_dir(l, i);
      } }
    } }
    { const int _e11 = n_layer;
    for (i = n_cloud_top; i <= _e11; ++i) {
      { const int _e12 = n_profile;
      for (l = 1; l <= _e12; ++l) {
        tau_clr_dir_f(l, i) = tau_dir(l, i);
      } }
    } }
  }
}

}  // namespace lfric::physics
