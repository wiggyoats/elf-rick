// opt_prop_inhom_corr_cairns (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/opt_prop_inhom_corr_cairns.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// opt_prop_inhom_corr_cairns (opt_prop_inhom_corr_cairns.f90 lines 33-154)
void opt_prop_inhom_corr_cairns(int n_layer, int n_cloud_top, int* n_cloud_profile_p, int* i_cloud_profile_p, lg l_rescale, int n_order_forward, double* rel_var_dens_p, double* k_ext_tot_cloud_p, double* k_ext_scat_cloud_p, double* phase_fnc_cloud_p, double* forward_scatter_cloud_p, int nd_profile, int nd_layer, int id_ct) {
  Fa<int, 1> n_cloud_profile(n_cloud_profile_p, id_ct, nd_layer);
  Fa<int, 2> i_cloud_profile(i_cloud_profile_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 2> rel_var_dens(rel_var_dens_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 2> k_ext_tot_cloud(k_ext_tot_cloud_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 2> k_ext_scat_cloud(k_ext_scat_cloud_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 2> phase_fnc_cloud(phase_fnc_cloud_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 2> forward_scatter_cloud(forward_scatter_cloud_p, 1, nd_profile, id_ct, nd_layer);
  constexpr double tiny_k = std::numeric_limits<double>::min();
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "OPT_PROP_INHOM_CORR_CAIRNS";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double asymmetry_process = uninit_value<double>();
  [[maybe_unused]] double omega_process = uninit_value<double>();
  [[maybe_unused]] double k_ext_tot_corr = uninit_value<double>();
  [[maybe_unused]] double omega_process_corr = uninit_value<double>();
  [[maybe_unused]] double asymmetry_process_corr = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_layer;
  for (i = n_cloud_top; i <= _e1; ++i) {
    { const int _e2 = n_cloud_profile(i);
    for (ll = 1; ll <= _e2; ++ll) {
      l = i_cloud_profile(ll, i);
      k_ext_tot_corr = (1.0 / ((1.0 + rel_var_dens(l, i))));
      if ((k_ext_scat_cloud(l, i) > tiny_k)) {
        asymmetry_process = (phase_fnc_cloud(l, i) / k_ext_scat_cloud(l, i));
        omega_process = (k_ext_scat_cloud(l, i) / k_ext_tot_cloud(l, i));
        omega_process_corr = (1.0 / ((1.0 + (rel_var_dens(l, i) * ((1.0 - omega_process))))));
        asymmetry_process_corr = (((1.0 + (rel_var_dens(l, i) * ((1.0 - omega_process))))) / ((1.0 + (rel_var_dens(l, i) * ((1.0 - (omega_process * asymmetry_process)))))));
        k_ext_scat_cloud(l, i) = ((k_ext_scat_cloud(l, i) * k_ext_tot_corr) * omega_process_corr);
        phase_fnc_cloud(l, i) = (((phase_fnc_cloud(l, i) * k_ext_tot_corr) * omega_process_corr) * asymmetry_process_corr);
        if (l_rescale) {
          forward_scatter_cloud(l, i) = (((forward_scatter_cloud(l, i) * k_ext_tot_corr) * omega_process_corr) * fipow(asymmetry_process_corr, n_order_forward));
        }
      }
      k_ext_tot_cloud(l, i) = (k_ext_tot_cloud(l, i) * k_ext_tot_corr);
    } }
  } }
}

}  // namespace lfric::physics
