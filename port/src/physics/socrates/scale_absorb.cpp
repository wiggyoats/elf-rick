// scale_absorb (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/scale_absorb.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/scale_wenyi.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/vectlib_mod.hpp"

namespace lfric::physics {

// scale_absorb (scale_absorb.f90 lines 29-297)
void scale_absorb(int& ierr, int n_profile, int n_layer, double* p_p, double* t_p, double* gas_frac_rescaled_p, int i_fnc, double p_reference, double t_reference, double* scale_parameter_p, int iex, int i_band, lg l_doppler, double doppler_correction, int nd_profile, int nd_layer, int nd_scale_variable) {
  using rad_pcf::i_err_fatal;
  using rad_pcf::ip_scale_power_law;
  using rad_pcf::ip_scale_power_quad;
  using rad_pcf::ip_scale_doppler_quad;
  using rad_pcf::ip_scale_dbl_pow_law;
  using rad_pcf::ip_scale_fnc_null;
  using rad_pcf::ip_scale_dbl_pow_quad;
  using rad_pcf::ip_scale_wenyi;
  using scale_wenyi::plg;
  using scale_wenyi::ttb;
  using scale_wenyi::tto;
  using scale_wenyi::gk250b;
  using scale_wenyi::gk4;
  using scale_wenyi::gk6;
  using errormessagelength_mod::errormessagelength;
  Fa<double, 2> p(p_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> t(t_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> gas_frac_rescaled(gas_frac_rescaled_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> scale_parameter(scale_parameter_p, 1, nd_scale_variable);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SCALE_ABSORB";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int jp = uninit_value<int>();
  [[maybe_unused]] int jp1 = uninit_value<int>();
  [[maybe_unused]] int jt = uninit_value<int>();
  [[maybe_unused]] int jt1 = uninit_value<int>();
  [[maybe_unused]] double pressure_offset = uninit_value<double>();
  [[maybe_unused]] double cgp = uninit_value<double>();
  [[maybe_unused]] double gkpb = uninit_value<double>();
  [[maybe_unused]] double gkpc = uninit_value<double>();
  [[maybe_unused]] Fal<double, 2> pwk_in; pwk_in.allocate(1, n_profile, 1, n_layer);
  [[maybe_unused]] Fal<double, 2> pwk; pwk.allocate(1, n_profile, 1, n_layer);
  [[maybe_unused]] Fal<double, 2> twk_in; twk_in.allocate(1, n_profile, 1, n_layer);
  [[maybe_unused]] Fal<double, 2> twk; twk.allocate(1, n_profile, 1, n_layer);
  [[maybe_unused]] Fal<double, 2> sp1; sp1.allocate(1, n_profile, 1, n_layer);
  [[maybe_unused]] Fal<double, 2> sp2; sp2.allocate(1, n_profile, 1, n_layer);
  [[maybe_unused]] int n_input = uninit_value<int>();
  [[maybe_unused]] double tmp = uninit_value<double>();
  [[maybe_unused]] double t_inv = uninit_value<double>();
  [[maybe_unused]] double p_ref_off_inv = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage(errormessagelength, ' ');
  if (l_doppler) {
    pressure_offset = doppler_correction;
  } else {
    pressure_offset = 0.0e+00;
  }
  if (((((i_fnc == ip_scale_power_law)) || ((i_fnc == ip_scale_power_quad))) || ((i_fnc == ip_scale_doppler_quad)))) {
    { const int _e1 = n_layer;
    for (i = 1; i <= _e1; ++i) {
      { const int _e2 = n_profile;
      for (l = 1; l <= _e2; ++l) {
        sp1(l, i) = scale_parameter(1);
        sp2(l, i) = scale_parameter(2);
      } }
    } }
    n_input = ((n_layer) * n_profile);
  }
  if ((i_fnc == ip_scale_power_law)) {
    t_inv = (1.0 / t_reference);
    p_ref_off_inv = (1.0 / ((p_reference + pressure_offset)));
    { const int _e3 = n_layer;
    for (i = 1; i <= _e3; ++i) {
      { const int _e4 = n_profile;
      for (l = 1; l <= _e4; ++l) {
        pwk_in(l, i) = (((p(l, i) + pressure_offset)) * p_ref_off_inv);
        twk_in(l, i) = (t(l, i) * t_inv);
      } }
    } }
    rtor_v(n_input, pwk_in.p, sp1.p, pwk.p);
    rtor_v(n_input, twk_in.p, sp2.p, twk.p);
    { const int _e5 = n_layer;
    for (i = 1; i <= _e5; ++i) {
      { const int _e6 = n_profile;
      for (l = 1; l <= _e6; ++l) {
        gas_frac_rescaled(l, i) = (pwk(l, i) * twk(l, i));
      } }
    } }
  } else if ((i_fnc == ip_scale_dbl_pow_law)) {
    { const int _e7 = n_layer;
    for (i = 1; i <= _e7; ++i) {
      { const int _e8 = n_profile;
      for (l = 1; l <= _e8; ++l) {
        if ((p(l, i) > scale_parameter(5))) {
          gas_frac_rescaled(l, i) = std::exp(((scale_parameter(3) * std::log((p(l, i) / scale_parameter(5)))) + (scale_parameter(4) * std::log((t(l, i) / scale_parameter(6))))));
        } else {
          gas_frac_rescaled(l, i) = std::exp(((scale_parameter(1) * std::log((p(l, i) / scale_parameter(5)))) + (scale_parameter(2) * std::log((t(l, i) / scale_parameter(6))))));
        }
      } }
    } }
  } else if ((i_fnc == ip_scale_fnc_null)) {
    return;
  } else if ((i_fnc == ip_scale_power_quad)) {
    p_ref_off_inv = (1.0 / ((p_reference + pressure_offset)));
    { const int _e9 = n_layer;
    for (i = 1; i <= _e9; ++i) {
      { const int _e10 = n_profile;
      for (l = 1; l <= _e10; ++l) {
        pwk_in(l, i) = (((p(l, i) + pressure_offset)) * p_ref_off_inv);
      } }
    } }
    rtor_v(n_input, pwk_in.p, sp1.p, pwk.p);
    t_inv = (1.0 / t_reference);
    { const int _e11 = n_layer;
    for (i = 1; i <= _e11; ++i) {
      { const int _e12 = n_profile;
      for (l = 1; l <= _e12; ++l) {
        tmp = ((t(l, i) * t_inv) - 1.0);
        gas_frac_rescaled(l, i) = (pwk(l, i) * (((1.0e+00 + (tmp * scale_parameter(2))) + ((scale_parameter(3) * tmp) * tmp))));
      } }
    } }
  } else if ((i_fnc == ip_scale_dbl_pow_quad)) {
    { const int _e13 = n_layer;
    for (i = 1; i <= _e13; ++i) {
      { const int _e14 = n_profile;
      for (l = 1; l <= _e14; ++l) {
        if ((p(l, i) > scale_parameter(7))) {
          gas_frac_rescaled(l, i) = (std::exp((scale_parameter(4) * std::log((p(l, i) / scale_parameter(7))))) * (((1.0e+00 + (scale_parameter(5) * (((t(l, i) / scale_parameter(8)) - 1.0e+00)))) + (scale_parameter(6) * fipow((((t(l, i) / scale_parameter(8)) - 1.0e+00)), 2)))));
        } else {
          gas_frac_rescaled(l, i) = (std::exp((scale_parameter(1) * std::log((p(l, i) / scale_parameter(7))))) * (((1.0e+00 + (scale_parameter(2) * (((t(l, i) / scale_parameter(8)) - 1.0e+00)))) + (scale_parameter(3) * fipow((((t(l, i) / scale_parameter(8)) - 1.0e+00)), 2)))));
        }
      } }
    } }
  } else if ((i_fnc == ip_scale_doppler_quad)) {
    { const int _e15 = n_layer;
    for (i = 1; i <= _e15; ++i) {
      { const int _e16 = n_profile;
      for (l = 1; l <= _e16; ++l) {
        pwk_in(l, i) = (((p(l, i) + scale_parameter(2))) / ((p_reference + scale_parameter(2))));
      } }
    } }
    rtor_v(n_input, pwk_in.p, sp1.p, pwk.p);
    t_inv = (1.0 / t_reference);
    { const int _e17 = n_layer;
    for (i = 1; i <= _e17; ++i) {
      { const int _e18 = n_profile;
      for (l = 1; l <= _e18; ++l) {
        tmp = ((t(l, i) * t_inv) - 1.0);
        gas_frac_rescaled(l, i) = (pwk(l, i) * (((1.0e+00 + (tmp * scale_parameter(3))) + ((scale_parameter(4) * tmp) * tmp))));
      } }
    } }
  } else if ((i_fnc == ip_scale_wenyi)) {
    if ((i_band == 4)) {
      { const int _e19 = n_layer;
      for (i = 1; i <= _e19; ++i) {
        { const int _e20 = n_profile;
        for (l = 1; l <= _e20; ++l) {
          cgp = fmax2((-5.5), std::log((p(l, i) / 100.0)));
          jp = (static_cast<int>((((5.5 + cgp)) * 2.0)) + 1);
          jp = std::min<int>(std::max<int>(jp, 1), 26);
          jp1 = std::min<int>((jp + 1), 26);
          jt = static_cast<int>(((((t(l, i) - 240.0)) / 20.0) + 7.0));
          jt = std::min<int>(std::max<int>(jt, 1), 10);
          jt1 = std::min<int>((jt + 1), 10);
          gkpb = (gk4(jt, jp, iex) + ((((gk4(jt, jp1, iex) - gk4(jt, jp, iex))) * ((cgp - plg(jp)))) * 2.0));
          gkpc = (gk4(jt1, jp, iex) + ((((gk4(jt1, jp1, iex) - gk4(jt1, jp, iex))) * ((cgp - plg(jp)))) * 2.0));
          gas_frac_rescaled(l, i) = (((gkpb + ((((gkpc - gkpb)) * ((t(l, i) - ttb(jt)))) / 20.0))) / gk250b(iex));
        } }
      } }
    } else if ((i_band == 6)) {
      { const int _e21 = n_layer;
      for (i = 1; i <= _e21; ++i) {
        { const int _e22 = n_profile;
        for (l = 1; l <= _e22; ++l) {
          cgp = fmax2((-5.5), std::log((p(l, i) / 100.0)));
          jp = (static_cast<int>((((5.5 + cgp)) * 2.0)) + 1);
          jp = std::min<int>(std::max<int>(jp, 1), 26);
          jp1 = std::min<int>((jp + 1), 26);
          jt = static_cast<int>(((((t(l, i) - 240.0)) / 20.0) + 5.0));
          jt = std::min<int>(std::max<int>(jt, 1), 9);
          jt1 = std::min<int>((jt + 1), 9);
          gkpb = (gk6(jt, jp, iex) + ((((gk6(jt, jp1, iex) - gk6(jt, jp, iex))) * ((cgp - plg(jp)))) * 2.0));
          gkpc = (gk6(jt1, jp, iex) + ((((gk6(jt1, jp1, iex) - gk6(jt1, jp, iex))) * ((cgp - plg(jp)))) * 2.0));
          gas_frac_rescaled(l, i) = ((gkpb + ((((gkpc - gkpb)) * ((t(l, i) - tto(jt)))) / 20.0)));
        } }
      } }
    }
  } else {
    cmessage = "*** Error: an illegal type of scaling has been given.";
    ierr = i_err_fatal;
    throw std::runtime_error("scale_absorb: error exit (ereport): " + ftrim(cmessage));
  }
}

}  // namespace lfric::physics
