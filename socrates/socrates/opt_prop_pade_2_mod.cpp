// opt_prop_pade_2_mod (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/opt_prop_pade_2_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// opt_prop_pade_2 (opt_prop_pade_2_mod.f90 lines 27-153)
void opt_prop_pade_2(int id_ct, int first_layer, int last_layer, Fa<int, 1> n_cloud_profile_a, Fa<int, 2> i_cloud_profile_a, Fa<double, 1> cloud_parameter_a, Fa<double, 2> cond_mass_frac_a, Fa<double, 2> radius_effect_a, Fa<double, 2> k_ext_tot_a, Fa<double, 2> k_ext_scat_a, Fa<double, 2> asymmetry_a, Fa<double, 3> phase_fnc_weighted_a, Fa<double, 2> forward_scat_weighted_a) {
  Fa<int, 1> n_cloud_profile = n_cloud_profile_a.rebase(id_ct);
  Fa<int, 2> i_cloud_profile = i_cloud_profile_a.rebase(1, id_ct);
  Fa<double, 1> cloud_parameter = cloud_parameter_a.rebase(1);
  Fa<double, 2> cond_mass_frac = cond_mass_frac_a.rebase(1, id_ct);
  Fa<double, 2> radius_effect = radius_effect_a.rebase(1, id_ct);
  Fa<double, 2> k_ext_tot = k_ext_tot_a.rebase(1, id_ct);
  Fa<double, 2> k_ext_scat = k_ext_scat_a.rebase(1, id_ct);
  Fa<double, 2> asymmetry = asymmetry_a.rebase(1, id_ct);
  Fa<double, 3> phase_fnc_weighted = phase_fnc_weighted_a.rebase(1, id_ct, 1);
  Fa<double, 2> forward_scat_weighted = forward_scat_weighted_a.rebase(1, id_ct);
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  auto calc_k_ext_tot = [&]() -> void {
    k_ext_tot(l, i) = ((cond_mass_frac(l, i) * ((cloud_parameter(1) + (radius_effect(l, i) * ((cloud_parameter(2) + (radius_effect(l, i) * cloud_parameter(3)))))))) / ((1.0e+00 + (radius_effect(l, i) * ((cloud_parameter(4) + (radius_effect(l, i) * ((cloud_parameter(5) + (radius_effect(l, i) * cloud_parameter(6)))))))))));
  };
  auto calc_k_ext_scat = [&]() -> void {
    k_ext_scat(l, i) = (k_ext_tot(l, i) * ((1.0e+00 - (((cloud_parameter(7) + (radius_effect(l, i) * ((cloud_parameter(8) + (radius_effect(l, i) * cloud_parameter(9))))))) / ((1.0e+00 + (radius_effect(l, i) * ((cloud_parameter(10) + (radius_effect(l, i) * cloud_parameter(11)))))))))));
  };
  auto calc_asymmetry = [&]() -> void {
    asymmetry(l, i) = (((cloud_parameter(12) + (radius_effect(l, i) * ((cloud_parameter(13) + (radius_effect(l, i) * cloud_parameter(14))))))) / ((1.0e+00 + (radius_effect(l, i) * ((cloud_parameter(15) + (radius_effect(l, i) * cloud_parameter(16))))))));
    phase_fnc_weighted(l, i, 1) = (k_ext_scat(l, i) * asymmetry(l, i));
  };
  auto calc_forward_scat = [&]() -> void {
    forward_scat_weighted(l, i) = (phase_fnc_weighted(l, i, 1) * asymmetry(l, i));
  };
  if (((((forward_scat_weighted.p != nullptr) && (phase_fnc_weighted.p != nullptr)) && (asymmetry.p != nullptr)) && (k_ext_scat.p != nullptr))) {
    { const int _e1 = last_layer;
    for (i = first_layer; i <= _e1; ++i) {
      { const int _e2 = n_cloud_profile(i);
      for (ll = 1; ll <= _e2; ++ll) {
        l = i_cloud_profile(ll, i);
        calc_k_ext_tot();
        calc_k_ext_scat();
        calc_asymmetry();
        calc_forward_scat();
      } }
    } }
  } else if ((((phase_fnc_weighted.p != nullptr) && (asymmetry.p != nullptr)) && (k_ext_scat.p != nullptr))) {
    { const int _e3 = last_layer;
    for (i = first_layer; i <= _e3; ++i) {
      { const int _e4 = n_cloud_profile(i);
      for (ll = 1; ll <= _e4; ++ll) {
        l = i_cloud_profile(ll, i);
        calc_k_ext_tot();
        calc_k_ext_scat();
        calc_asymmetry();
      } }
    } }
  } else if ((k_ext_scat.p != nullptr)) {
    { const int _e5 = last_layer;
    for (i = first_layer; i <= _e5; ++i) {
      { const int _e6 = n_cloud_profile(i);
      for (ll = 1; ll <= _e6; ++ll) {
        l = i_cloud_profile(ll, i);
        calc_k_ext_tot();
        calc_k_ext_scat();
      } }
    } }
  } else {
    { const int _e7 = last_layer;
    for (i = first_layer; i <= _e7; ++i) {
      { const int _e8 = n_cloud_profile(i);
      for (ll = 1; ll <= _e8; ++ll) {
        l = i_cloud_profile(ll, i);
        calc_k_ext_tot();
      } }
    } }
  }
}

}  // namespace lfric::physics
