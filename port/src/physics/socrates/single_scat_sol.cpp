// single_scat_sol (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/single_scat_sol.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_ccf.hpp"

namespace lfric::physics {

// single_scat_sol (single_scat_sol.f90 lines 39-352)
void single_scat_sol(int n_profile, int n_layer, int n_direction, double* direction_p, int n_viewing_level, int* i_rad_layer_p, double* frac_rad_layer_p, double* i_direct_p, double* mu_0_p, double* tau_p, double* omega_p, double* phase_fnc_solar_p, double* radiance_p, int nd_profile, int nd_radiance_profile, int nd_layer, int nd_direction, int nd_viewing_level) {
  using rad_ccf::pi;
  Fa<double, 3> direction(direction_p, 1, nd_radiance_profile, 1, nd_direction, 1, 2);
  Fa<int, 1> i_rad_layer(i_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 1> frac_rad_layer(frac_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 2> i_direct(i_direct_p, 1, nd_profile, 0, nd_layer);
  Fa<double, 1> mu_0(mu_0_p, 1, nd_profile);
  Fa<double, 2> tau(tau_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> omega(omega_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 3> phase_fnc_solar(phase_fnc_solar_p, 1, nd_radiance_profile, 1, nd_layer, 1, nd_direction);
  Fa<double, 3> radiance(radiance_p, 1, nd_radiance_profile, 1, nd_viewing_level, 1, nd_direction);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SINGLE_SCAT_SOL";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ii = uninit_value<int>();
  [[maybe_unused]] int ir = uninit_value<int>();
  [[maybe_unused]] int id = uninit_value<int>();
  [[maybe_unused]] int n_list_up = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> list_up; list_up.allocate(1, nd_profile);
  [[maybe_unused]] int n_list_down = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> list_down; list_down.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> geom; geom.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> m_slant_depth_near; m_slant_depth_near.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> m_slant_depth_far; m_slant_depth_far.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> tau_i; tau_i.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> trans_d; trans_d.allocate(1, nd_profile);
  [[maybe_unused]] double d_mu = uninit_value<double>();
  [[maybe_unused]] double eps_r = uninit_value<double>();
  [[maybe_unused]] double sq_eps_r = uninit_value<double>();
  [[maybe_unused]] double eta = uninit_value<double>();
  [[maybe_unused]] double eta_nm = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  eps_r = std::numeric_limits<double>::epsilon();
  sq_eps_r = std::sqrt(eps_r);
  { const int _e1 = n_direction;
  for (id = 1; id <= _e1; ++id) {
    n_list_up = 0;
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      if ((direction(l, id, 1) > 0.0e+00)) {
        n_list_up = (n_list_up + 1);
        list_up(n_list_up) = l;
      }
    } }
    n_list_down = 0;
    { const int _e3 = n_profile;
    for (l = 1; l <= _e3; ++l) {
      if ((direction(l, id, 1) < 0.0e+00)) {
        n_list_down = (n_list_down + 1);
        list_down(n_list_down) = l;
      }
    } }
    { const int _e4 = n_layer;
    for (i = 1; i <= _e4; ++i) {
      { const int _e5 = n_viewing_level;
      for (ir = 1; ir <= _e5; ++ir) {
        if ((i >= i_rad_layer(ir))) {
          if ((i > i_rad_layer(ir))) {
            { const int _e6 = n_list_up;
            for (ll = 1; ll <= _e6; ++ll) {
              l = list_up(ll);
              m_slant_depth_near(l) = (((1.0e+00 - frac_rad_layer(ir))) * tau(l, i_rad_layer(ir)));
            } }
            { const int _e7 = (i - 1);
            for (ii = (i_rad_layer(ir) + 1); ii <= _e7; ++ii) {
              { const int _e8 = n_list_up;
              for (ll = 1; ll <= _e8; ++ll) {
                l = list_up(ll);
                m_slant_depth_near(l) = (m_slant_depth_near(l) + tau(l, ii));
              } }
            } }
            { const int _e9 = n_list_up;
            for (ll = 1; ll <= _e9; ++ll) {
              l = list_up(ll);
              m_slant_depth_near(l) = (-(m_slant_depth_near(l) / direction(l, id, 1)));
              m_slant_depth_far(l) = (m_slant_depth_near(l) - (tau(l, i) / direction(l, id, 1)));
              tau_i(l) = tau(l, i);
              trans_d(l) = 1.0e+00;
            } }
          } else if ((i == i_rad_layer(ir))) {
            { const int _e10 = n_list_up;
            for (ll = 1; ll <= _e10; ++ll) {
              l = list_up(ll);
              m_slant_depth_near(l) = 0.0e+00;
              m_slant_depth_far(l) = (-((((1.0e+00 - frac_rad_layer(ir))) * tau(l, i)) / direction(l, id, 1)));
              tau_i(l) = (((1.0e+00 - frac_rad_layer(ir))) * tau(l, i));
              trans_d(l) = std::exp((-((frac_rad_layer(ir) * tau(l, i)) / mu_0(l))));
            } }
          }
          { const int _e11 = n_list_up;
          for (ll = 1; ll <= _e11; ++ll) {
            l = list_up(ll);
            geom(l) = (((mu_0(l) / ((mu_0(l) + direction(l, id, 1))))) * ((std::exp(m_slant_depth_near(l)) - std::exp((m_slant_depth_far(l) - (tau_i(l) / mu_0(l)))))));
            radiance(l, ir, id) = (radiance(l, ir, id) + ((((i_direct(l, (i - 1)) * trans_d(l)) * geom(l)) * ((omega(l, i) / ((4.0e+00 * pi))))) * phase_fnc_solar(l, i, id)));
          } }
        }
        if ((i <= i_rad_layer(ir))) {
          if ((i < i_rad_layer(ir))) {
            { const int _e12 = n_list_down;
            for (ll = 1; ll <= _e12; ++ll) {
              l = list_down(ll);
              m_slant_depth_near(l) = (frac_rad_layer(ir) * tau(l, i_rad_layer(ir)));
            } }
            { const int _e13 = (i + 1); const int _s14 = (-1);
            for (ii = (i_rad_layer(ir) - 1); _s14 > 0 ? ii <= _e13 : ii >= _e13; ii += _s14) {
              { const int _e15 = n_list_down;
              for (ll = 1; ll <= _e15; ++ll) {
                l = list_down(ll);
                m_slant_depth_near(l) = (m_slant_depth_near(l) + tau(l, ii));
              } }
            } }
            { const int _e16 = n_list_down;
            for (ll = 1; ll <= _e16; ++ll) {
              l = list_down(ll);
              m_slant_depth_near(l) = (m_slant_depth_near(l) / direction(l, id, 1));
              m_slant_depth_far(l) = (m_slant_depth_near(l) + (tau(l, i) / direction(l, id, 1)));
              tau_i(l) = tau(l, i);
            } }
          } else {
            { const int _e17 = n_list_down;
            for (ll = 1; ll <= _e17; ++ll) {
              l = list_down(ll);
              tau_i(l) = (frac_rad_layer(ir) * tau(l, i));
              m_slant_depth_near(l) = 0.0e+00;
              m_slant_depth_far(l) = (tau_i(l) / direction(l, id, 1));
            } }
          }
          { const int _e18 = n_list_down;
          for (ll = 1; ll <= _e18; ++ll) {
            l = list_down(ll);
            d_mu = (mu_0(l) + direction(l, id, 1));
            eta = (eps_r / ((d_mu + fsign(sq_eps_r, d_mu))));
            eta_nm = ((1.0e+00 - ((eta * tau_i(l)) / ((mu_0(l) * direction(l, id, 1))))));
            geom(l) = (((mu_0(l) / ((d_mu + eta)))) * (((std::exp((m_slant_depth_near(l) - (tau_i(l) / mu_0(l)))) * eta_nm) - std::exp(m_slant_depth_far(l)))));
            radiance(l, ir, id) = (radiance(l, ir, id) + (((i_direct(l, (i - 1)) * geom(l)) * ((omega(l, i) / ((4.0e+00 * pi))))) * phase_fnc_solar(l, i, id)));
          } }
        }
      } }
    } }
  } }
}

}  // namespace lfric::physics
