// opt_prop_ukca_aerosol (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/opt_prop_ukca_aerosol.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// opt_prop_ukca_aerosol (opt_prop_ukca_aerosol.f90 lines 35-219)
void opt_prop_ukca_aerosol(int n_profile, int first_layer, int last_layer, int n_order_phase, lg l_rescale, int n_order_forward, int n_ukca_mode, double* ukca_modal_mixr_p, double* ukca_absorption_p, double* ukca_scattering_p, double* ukca_asymmetry_p, double* k_ext_tot_p, double* k_ext_scat_p, double* phase_fnc_p, double* forward_scatter_p, int nd_profile, int nd_layer, int id_lt, int id_lb, int nd_ukca_mode, int nd_max_order) {
  Fa<double, 3> ukca_modal_mixr(ukca_modal_mixr_p, 1, nd_profile, 1, nd_layer, 1, nd_ukca_mode);
  Fa<double, 3> ukca_absorption(ukca_absorption_p, 1, nd_profile, 1, nd_layer, 1, nd_ukca_mode);
  Fa<double, 3> ukca_scattering(ukca_scattering_p, 1, nd_profile, 1, nd_layer, 1, nd_ukca_mode);
  Fa<double, 3> ukca_asymmetry(ukca_asymmetry_p, 1, nd_profile, 1, nd_layer, 1, nd_ukca_mode);
  Fa<double, 2> k_ext_tot(k_ext_tot_p, 1, nd_profile, id_lt, id_lb);
  Fa<double, 2> k_ext_scat(k_ext_scat_p, 1, nd_profile, id_lt, id_lb);
  Fa<double, 3> phase_fnc(phase_fnc_p, 1, nd_profile, id_lt, id_lb, 1, nd_max_order);
  Fa<double, 2> forward_scatter(forward_scatter_p, 1, nd_profile, id_lt, id_lb);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "OPT_PROP_UKCA_AEROSOL";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ls = uninit_value<int>();
  [[maybe_unused]] Fal<double, 1> k_scatter; k_scatter.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> asymmetry; asymmetry.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> ks_phf; ks_phf.allocate(1, nd_profile);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_ukca_mode;
  for (j = 1; j <= _e1; ++j) {
    { const int _e2 = last_layer;
    for (i = first_layer; i <= _e2; ++i) {
      { const int _e3 = n_profile;
      for (l = 1; l <= _e3; ++l) {
        k_ext_tot(l, i) = (k_ext_tot(l, i) + (ukca_modal_mixr(l, i, j) * ukca_absorption(l, i, j)));
        k_scatter(l) = (ukca_modal_mixr(l, i, j) * ukca_scattering(l, i, j));
        k_ext_scat(l, i) = (k_ext_scat(l, i) + k_scatter(l));
      } }
      { const int _e4 = n_profile;
      for (l = 1; l <= _e4; ++l) {
        asymmetry(l) = ukca_asymmetry(l, i, j);
        phase_fnc(l, i, 1) = (phase_fnc(l, i, 1) + (k_scatter(l) * asymmetry(l)));
      } }
      if ((l_rescale || ((n_order_phase >= 2)))) {
        { const int _e5 = n_profile;
        for (l = 1; l <= _e5; ++l) {
          ks_phf(l) = (k_scatter(l) * asymmetry(l));
        } }
      }
      { const int _e6 = n_order_phase;
      for (ls = 2; ls <= _e6; ++ls) {
        { const int _e7 = n_profile;
        for (l = 1; l <= _e7; ++l) {
          ks_phf(l) = (ks_phf(l) * asymmetry(l));
          phase_fnc(l, i, ls) = (phase_fnc(l, i, ls) + ks_phf(l));
        } }
      } }
      if (l_rescale) {
        if ((n_order_forward == n_order_phase)) {
          { const int _e8 = n_profile;
          for (l = 1; l <= _e8; ++l) {
            forward_scatter(l, i) = (forward_scatter(l, i) + ks_phf(l));
          } }
        } else if ((n_order_forward == (n_order_phase + 1))) {
          { const int _e9 = n_profile;
          for (l = 1; l <= _e9; ++l) {
            forward_scatter(l, i) = (forward_scatter(l, i) + (ks_phf(l) * asymmetry(l)));
          } }
        } else {
          { const int _e10 = n_profile;
          for (l = 1; l <= _e10; ++l) {
            forward_scatter(l, i) = (forward_scatter(l, i) + (k_scatter(l) * fipow(asymmetry(l), n_order_forward)));
          } }
        }
      }
    } }
  } }
}

}  // namespace lfric::physics
