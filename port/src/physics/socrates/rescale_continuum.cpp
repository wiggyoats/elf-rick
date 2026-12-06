// rescale_continuum (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/rescale_continuum.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/rad_ccf.hpp"
#include "physics/socrates/vectlib_mod.hpp"
#include "physics/socrates/def_control.hpp"

namespace lfric::physics {

// rescale_continuum (rescale_continuum.f90 lines 30-195)
void rescale_continuum(strctrl& control, int n_profile, int n_layer, int i_continuum, double* p_p, double* t_p, double* density_p, double* water_frac_p, double* amount_continuum_p, int i_fnc, double p_reference, double t_reference, double* scale_parameter_p, int nd_profile, int nd_layer, int nd_scale_variable) {
  using rad_pcf::ip_frn_continuum;
  using rad_pcf::ip_self_continuum;
  using rad_pcf::ip_scale_power_law;
  using rad_pcf::ip_scale_power_quad;
  using rad_ccf::mol_weight_air;
  using rad_ccf::repsilon;
  Fa<double, 2> p(p_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> t(t_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> density(density_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> water_frac(water_frac_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> amount_continuum(amount_continuum_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> scale_parameter(scale_parameter_p, 1, nd_scale_variable);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "RESCALE_CONTINUUM";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> molar_density_water; molar_density_water.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> pwk_in; pwk_in.allocate(1, n_profile, 1, n_layer);
  [[maybe_unused]] Fal<double, 2> pwk; pwk.allocate(1, n_profile, 1, n_layer);
  [[maybe_unused]] Fal<double, 2> twk_in; twk_in.allocate(1, n_profile, 1, n_layer);
  [[maybe_unused]] Fal<double, 2> twk; twk.allocate(1, n_profile, 1, n_layer);
  [[maybe_unused]] Fal<double, 2> sp1; sp1.allocate(1, n_profile, 1, n_layer);
  [[maybe_unused]] Fal<double, 2> sp2; sp2.allocate(1, n_profile, 1, n_layer);
  [[maybe_unused]] int n_input = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_layer;
  for (i = 1; i <= _e1; ++i) {
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      sp1(l, i) = scale_parameter(1);
      sp2(l, i) = scale_parameter(2);
    } }
  } }
  n_input = ((n_layer) * n_profile);
  { const int _e3 = n_layer;
  for (i = 1; i <= _e3; ++i) {
    { const int _e4 = n_profile;
    for (l = 1; l <= _e4; ++l) {
      pwk_in(l, i) = (p(l, i) / p_reference);
    } }
  } }
  rtor_v(n_input, pwk_in.p, sp1.p, pwk.p);
  if ((i_fnc == ip_scale_power_law)) {
    { const int _e5 = n_layer;
    for (i = 1; i <= _e5; ++i) {
      { const int _e6 = n_profile;
      for (l = 1; l <= _e6; ++l) {
        twk_in(l, i) = (t(l, i) / t_reference);
      } }
    } }
    rtor_v(n_input, twk_in.p, sp2.p, twk.p);
    { const int _e7 = n_layer;
    for (i = 1; i <= _e7; ++i) {
      { const int _e8 = n_profile;
      for (l = 1; l <= _e8; ++l) {
        amount_continuum(l, i) = (pwk(l, i) * twk(l, i));
      } }
    } }
  } else if ((i_fnc == ip_scale_power_quad)) {
    { const int _e9 = n_layer;
    for (i = 1; i <= _e9; ++i) {
      { const int _e10 = n_profile;
      for (l = 1; l <= _e10; ++l) {
        amount_continuum(l, i) = (pwk(l, i) * (((1.0e+00 + (scale_parameter(2) * (((t(l, i) / t_reference) - 1.0e+00)))) + (scale_parameter(3) * fipow((((t(l, i) / t_reference) - 1.0e+00)), 2)))));
      } }
    } }
  }
  if ((i_continuum == ip_self_continuum)) {
    { const int _e11 = n_layer;
    for (i = 1; i <= _e11; ++i) {
      { const int _e12 = n_profile;
      for (l = 1; l <= _e12; ++l) {
        molar_density_water(l, i) = ((density(l, i) * water_frac(l, i)) / ((repsilon * mol_weight_air)));
        amount_continuum(l, i) = ((amount_continuum(l, i) * molar_density_water(l, i)) * water_frac(l, i));
      } }
    } }
  } else if ((i_continuum == ip_frn_continuum)) {
    if (control.l_mixing_ratio) {
      { const int _e13 = n_layer;
      for (i = 1; i <= _e13; ++i) {
        { const int _e14 = n_profile;
        for (l = 1; l <= _e14; ++l) {
          amount_continuum(l, i) = (((amount_continuum(l, i) * density(l, i)) * water_frac(l, i)) / mol_weight_air);
        } }
      } }
    } else {
      { const int _e15 = n_layer;
      for (i = 1; i <= _e15; ++i) {
        { const int _e16 = n_profile;
        for (l = 1; l <= _e16; ++l) {
          amount_continuum(l, i) = ((((amount_continuum(l, i) * density(l, i)) * water_frac(l, i)) * ((1.0 - water_frac(l, i)))) / mol_weight_air);
        } }
      } }
    }
  }
}

}  // namespace lfric::physics
