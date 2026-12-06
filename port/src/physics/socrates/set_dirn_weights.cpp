// set_dirn_weights (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/set_dirn_weights.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/rad_ccf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"

namespace lfric::physics {

// set_dirn_weights (set_dirn_weights.f90 lines 33-642)
void set_dirn_weights(int n_profile, int ms, int ls_trunc, double* up_lm_p, int n_direction, double* mu_v_p, double* azim_factor_p, int n_viewing_level, int* i_rad_layer_p, double* frac_rad_layer_p, int i, int n_red_eigensystem, double* mu_p, double* eig_vec_p, int isolir, double* z_sol_p, double* mu_0_p, lg l_ir_source_quad, double* diff_planck_p, double* upm_c_p, int* k_sol_p, double* tau_p, double* omega_p, double* phase_fnc_p, double* weight_u_p, double* radiance_p, int nd_profile, int nd_layer, int nd_direction, int nd_viewing_level, int nd_red_eigensystem, int nd_max_order) {
  using rad_pcf::i_err_fatal;
  using rad_pcf::ip_infra_red;
  using rad_pcf::ip_solar;
  using rad_ccf::pi;
  using errormessagelength_mod::errormessagelength;
  Fa<double, 3> up_lm(up_lm_p, 1, nd_profile, 1, (nd_max_order + 1), 1, nd_direction);
  Fa<double, 2> mu_v(mu_v_p, 1, nd_profile, 1, nd_direction);
  Fa<double, 2> azim_factor(azim_factor_p, 1, nd_profile, 1, nd_direction);
  Fa<int, 1> i_rad_layer(i_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 1> frac_rad_layer(frac_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 2> mu(mu_p, 1, nd_profile, 1, nd_red_eigensystem);
  Fa<double, 3> eig_vec(eig_vec_p, 1, nd_profile, 1, (2 * nd_red_eigensystem), 1, nd_red_eigensystem);
  Fa<double, 2> z_sol(z_sol_p, 1, nd_profile, 1, ((ls_trunc + 1) - ms));
  Fa<double, 1> mu_0(mu_0_p, 1, nd_profile);
  Fa<double, 2> diff_planck(diff_planck_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> upm_c(upm_c_p, 1, nd_profile, 1, (2 * nd_red_eigensystem));
  Fa<int, 1> k_sol(k_sol_p, 1, nd_profile);
  Fa<double, 2> tau(tau_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> omega(omega_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 3> phase_fnc(phase_fnc_p, 1, nd_profile, 1, nd_layer, 1, nd_max_order);
  Fa<double, 4> weight_u(weight_u_p, 1, nd_profile, 1, nd_viewing_level, 1, nd_direction, 1, (2 * nd_red_eigensystem));
  Fa<double, 3> radiance(radiance_p, 1, nd_profile, 1, nd_viewing_level, 1, nd_direction);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SET_DIRN_WEIGHTS";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ir = uninit_value<int>();
  [[maybe_unused]] int id = uninit_value<int>();
  [[maybe_unused]] int ls = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int ii = uninit_value<int>();
  [[maybe_unused]] int n_list_up = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> list_up; list_up.allocate(1, nd_profile);
  [[maybe_unused]] int n_list_down = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> list_down; list_down.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> geom_solar; geom_solar.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> geom_integ_m; geom_integ_m.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> geom_integ_p; geom_integ_p.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> m_slant_depth_near; m_slant_depth_near.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> m_slant_depth_inc; m_slant_depth_inc.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> ls_sum_s; ls_sum_s.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 2> ls_sum_p; ls_sum_p.allocate(1, nd_profile, 1, nd_red_eigensystem);
  [[maybe_unused]] Fal<double, 2> ls_sum_m; ls_sum_m.allocate(1, nd_profile, 1, nd_red_eigensystem);
  [[maybe_unused]] Fal<double, 1> tau_i; tau_i.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> frac_tau_i; frac_tau_i.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> trans_top; trans_top.allocate(1, nd_profile);
  [[maybe_unused]] double d_mu = uninit_value<double>();
  [[maybe_unused]] double x = uninit_value<double>();
  [[maybe_unused]] double m1lsms = uninit_value<double>();
  [[maybe_unused]] double eps_r = uninit_value<double>();
  [[maybe_unused]] double sq_eps_r = uninit_value<double>();
  [[maybe_unused]] double eta = uninit_value<double>();
  [[maybe_unused]] double eta_nm = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  [[maybe_unused]] int ierr = uninit_value<int>();
  std::string cmessage(errormessagelength, ' ');
  eps_r = std::numeric_limits<double>::epsilon();
  sq_eps_r = std::sqrt(eps_r);
  { const int _e1 = n_direction;
  for (id = 1; id <= _e1; ++id) {
    n_list_up = 0;
    n_list_down = 0;
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      if ((mu_v(l, id) > 0.0e+00)) {
        n_list_up = (n_list_up + 1);
        list_up(n_list_up) = l;
      } else if ((mu_v(l, id) < 0.0e+00)) {
        n_list_down = (n_list_down + 1);
        list_down(n_list_down) = l;
      }
    } }
    if ((isolir == ip_solar)) {
      if ((ms == 0)) {
        { const int _e3 = n_profile;
        for (l = 1; l <= _e3; ++l) {
          ls_sum_s(l) = (up_lm(l, 1, id) * z_sol(l, 1));
        } }
      } else {
        { const int _e4 = n_profile;
        for (l = 1; l <= _e4; ++l) {
          ls_sum_s(l) = ((phase_fnc(l, i, ms) * up_lm(l, 1, id)) * z_sol(l, 1));
        } }
      }
      { const int _e5 = ls_trunc;
      for (ls = (ms + 1); ls <= _e5; ++ls) {
        { const int _e6 = n_profile;
        for (l = 1; l <= _e6; ++l) {
          ls_sum_s(l) = (ls_sum_s(l) + ((z_sol(l, ((ls + 1) - ms)) * phase_fnc(l, i, ls)) * up_lm(l, ((ls + 1) - ms), id)));
        } }
      } }
    }
    { const int _e7 = n_red_eigensystem;
    for (k = 1; k <= _e7; ++k) {
      if ((ms == 0)) {
        { const int _e8 = n_profile;
        for (l = 1; l <= _e8; ++l) {
          ls_sum_p(l, k) = (up_lm(l, 1, id) * eig_vec(l, 1, k));
          ls_sum_m(l, k) = ls_sum_p(l, k);
        } }
      } else {
        { const int _e9 = n_profile;
        for (l = 1; l <= _e9; ++l) {
          ls_sum_p(l, k) = ((phase_fnc(l, i, ms) * up_lm(l, 1, id)) * eig_vec(l, 1, k));
          ls_sum_m(l, k) = ls_sum_p(l, k);
        } }
      }
      { const int _e10 = ls_trunc;
      for (ls = (ms + 1); ls <= _e10; ++ls) {
        m1lsms = static_cast<double>((1 - (2 * (((ls + ms)) % 2))));
        { const int _e11 = n_profile;
        for (l = 1; l <= _e11; ++l) {
          x = ((phase_fnc(l, i, ls) * up_lm(l, ((ls + 1) - ms), id)) * eig_vec(l, ((ls + 1) - ms), k));
          ls_sum_p(l, k) = (ls_sum_p(l, k) + x);
          ls_sum_m(l, k) = (ls_sum_m(l, k) + (x * m1lsms));
        } }
      } }
    } }
    { const int _e12 = n_viewing_level;
    for (ir = 1; ir <= _e12; ++ir) {
      { const int _e13 = (2 * n_red_eigensystem);
      for (k = 1; k <= _e13; ++k) {
        { const int _e14 = n_profile;
        for (l = 1; l <= _e14; ++l) {
          weight_u(l, ir, id, k) = 0.0e+00;
        } }
      } }
      if ((i >= i_rad_layer(ir))) {
        if ((i > i_rad_layer(ir))) {
          { const int _e15 = n_list_up;
          for (ll = 1; ll <= _e15; ++ll) {
            l = list_up(ll);
            m_slant_depth_near(l) = (((1.0e+00 - frac_rad_layer(ir))) * tau(l, i_rad_layer(ir)));
          } }
          { const int _e16 = (i - 1);
          for (ii = (i_rad_layer(ir) + 1); ii <= _e16; ++ii) {
            { const int _e17 = n_list_up;
            for (ll = 1; ll <= _e17; ++ll) {
              l = list_up(ll);
              m_slant_depth_near(l) = (m_slant_depth_near(l) + tau(l, ii));
            } }
          } }
          { const int _e18 = n_list_up;
          for (ll = 1; ll <= _e18; ++ll) {
            l = list_up(ll);
            m_slant_depth_near(l) = (-(m_slant_depth_near(l) / mu_v(l, id)));
            m_slant_depth_inc(l) = (-(tau(l, i) / mu_v(l, id)));
            tau_i(l) = tau(l, i);
            frac_tau_i(l) = 1.0e+00;
          } }
          if ((isolir == ip_solar)) {
            { const int _e19 = n_list_up;
            for (ll = 1; ll <= _e19; ++ll) {
              l = list_up(ll);
              trans_top(l) = 1.0e+00;
            } }
          }
        } else if ((i == i_rad_layer(ir))) {
          { const int _e20 = n_list_up;
          for (ll = 1; ll <= _e20; ++ll) {
            l = list_up(ll);
            m_slant_depth_near(l) = 0.0e+00;
            frac_tau_i(l) = (1.0e+00 - frac_rad_layer(ir));
            tau_i(l) = (frac_tau_i(l) * tau(l, i));
            m_slant_depth_inc(l) = (-(tau_i(l) / mu_v(l, id)));
          } }
          if ((isolir == ip_solar)) {
            { const int _e21 = n_list_up;
            for (ll = 1; ll <= _e21; ++ll) {
              l = list_up(ll);
              trans_top(l) = std::exp((-((frac_rad_layer(ir) * tau(l, i)) / mu_0(l))));
            } }
          }
        }
        if ((isolir == ip_solar)) {
          { const int _e22 = n_list_up;
          for (ll = 1; ll <= _e22; ++ll) {
            l = list_up(ll);
            geom_solar(l) = ((((mu_0(l) / ((mu_0(l) + mu_v(l, id))))) * std::exp(m_slant_depth_near(l))) * ((1.0e+00 - std::exp((m_slant_depth_inc(l) - (tau_i(l) / mu_0(l)))))));
          } }
          { const int _e23 = n_list_up;
          for (ll = 1; ll <= _e23; ++ll) {
            l = list_up(ll);
            radiance(l, ir, id) = (radiance(l, ir, id) + ((((azim_factor(l, id) * ls_sum_s(l)) * omega(l, i)) * geom_solar(l)) * trans_top(l)));
          } }
        } else if ((isolir == ip_infra_red)) {
          if ((ms == 0)) {
            if (l_ir_source_quad) {
              cmessage = (std::string("Quadratic variation of the source function ") + std::string("not implemented for radiances."));
              ierr = i_err_fatal;
              throw std::runtime_error("set_dirn_weights: error exit (ereport): " + ftrim(cmessage));
            } else {
              { const int _e24 = n_list_up;
              for (ll = 1; ll <= _e24; ++ll) {
                l = list_up(ll);
                if ((m_slant_depth_inc(l) < (-sq_eps_r))) {
                  x = ((std::exp(m_slant_depth_near(l)) * ((1.0e+00 - std::exp(m_slant_depth_inc(l))))) / m_slant_depth_inc(l));
                } else {
                  x = (-(std::exp(m_slant_depth_near(l)) * ((1.0e+00 + (0.5e+00 * m_slant_depth_inc(l))))));
                }
                radiance(l, ir, id) = (radiance(l, ir, id) - (((((diff_planck(l, i) / pi)) * x) * frac_tau_i(l)) / ((1.0 - (omega(l, i) * phase_fnc(l, i, 1))))));
              } }
            }
          }
        }
        { const int _e25 = n_red_eigensystem;
        for (k = 1; k <= _e25; ++k) {
          { const int _e26 = n_list_up;
          for (ll = 1; ll <= _e26; ++ll) {
            l = list_up(ll);
            d_mu = (mu(l, k) - mu_v(l, id));
            eta = (eps_r / ((d_mu + fsign(sq_eps_r, d_mu))));
            x = (tau_i(l) / ((mu(l, k) * mu_v(l, id))));
            eta_nm = (1.0 - ((eta * x) * ((1.0 + ((0.5 * x) * d_mu)))));
            geom_integ_p(l) = ((((mu(l, k) / ((d_mu + eta)))) * std::exp(m_slant_depth_near(l))) * (((std::exp((-(tau_i(l) / mu(l, k)))) * eta_nm) - std::exp(m_slant_depth_inc(l)))));
            geom_integ_m(l) = ((((mu(l, k) / ((mu(l, k) + mu_v(l, id))))) * std::exp(m_slant_depth_near(l))) * ((std::exp((-(((tau(l, i) - tau_i(l))) / mu(l, k)))) - std::exp((m_slant_depth_inc(l) - (tau(l, i) / mu(l, k)))))));
          } }
          { const int _e27 = n_list_up;
          for (ll = 1; ll <= _e27; ++ll) {
            l = list_up(ll);
            weight_u(l, ir, id, k) = ((omega(l, i) * ls_sum_m(l, k)) * geom_integ_m(l));
            weight_u(l, ir, id, (k + n_red_eigensystem)) = ((omega(l, i) * ls_sum_p(l, k)) * geom_integ_p(l));
          } }
        } }
      }
      if ((i <= i_rad_layer(ir))) {
        if ((i < i_rad_layer(ir))) {
          { const int _e28 = n_list_down;
          for (ll = 1; ll <= _e28; ++ll) {
            l = list_down(ll);
            m_slant_depth_near(l) = (frac_rad_layer(ir) * tau(l, i_rad_layer(ir)));
          } }
          { const int _e29 = (i + 1); const int _s30 = (-1);
          for (ii = (i_rad_layer(ir) - 1); _s30 > 0 ? ii <= _e29 : ii >= _e29; ii += _s30) {
            { const int _e31 = n_list_down;
            for (ll = 1; ll <= _e31; ++ll) {
              l = list_down(ll);
              m_slant_depth_near(l) = (m_slant_depth_near(l) + tau(l, ii));
            } }
          } }
          { const int _e32 = n_list_down;
          for (ll = 1; ll <= _e32; ++ll) {
            l = list_down(ll);
            m_slant_depth_near(l) = (m_slant_depth_near(l) / mu_v(l, id));
            m_slant_depth_inc(l) = (tau(l, i) / mu_v(l, id));
            tau_i(l) = tau(l, i);
            frac_tau_i(l) = 1.0e+00;
          } }
        } else {
          { const int _e33 = n_list_down;
          for (ll = 1; ll <= _e33; ++ll) {
            l = list_down(ll);
            tau_i(l) = (frac_rad_layer(ir) * tau(l, i));
            m_slant_depth_near(l) = 0.0e+00;
            m_slant_depth_inc(l) = (tau_i(l) / mu_v(l, id));
            frac_tau_i(l) = frac_rad_layer(ir);
          } }
        }
        if ((isolir == ip_solar)) {
          { const int _e34 = n_list_down;
          for (ll = 1; ll <= _e34; ++ll) {
            l = list_down(ll);
            d_mu = (mu_0(l) + mu_v(l, id));
            eta = (eps_r / ((d_mu + fsign(sq_eps_r, d_mu))));
            x = (tau_i(l) / ((mu_0(l) * mu_v(l, id))));
            eta_nm = (1.0 - ((eta * x) * ((1.0 + ((0.5 * x) * d_mu)))));
            geom_solar(l) = ((((mu_0(l) / ((d_mu + eta)))) * std::exp(m_slant_depth_near(l))) * (((std::exp((-(tau_i(l) / mu_0(l)))) * eta_nm) - std::exp(m_slant_depth_inc(l)))));
          } }
          { const int _e35 = n_list_down;
          for (ll = 1; ll <= _e35; ++ll) {
            l = list_down(ll);
            radiance(l, ir, id) = (radiance(l, ir, id) + (((azim_factor(l, id) * ls_sum_s(l)) * omega(l, i)) * geom_solar(l)));
          } }
        } else if ((isolir == ip_infra_red)) {
          if ((ms == 0)) {
            if (l_ir_source_quad) {
              cmessage = (std::string("Quadratic variation of the source function ") + std::string("not implemented for radiances."));
              ierr = i_err_fatal;
              throw std::runtime_error("set_dirn_weights: error exit (ereport): " + ftrim(cmessage));
            } else {
              { const int _e36 = n_list_down;
              for (ll = 1; ll <= _e36; ++ll) {
                l = list_down(ll);
                if ((m_slant_depth_inc(l) < (-sq_eps_r))) {
                  x = ((std::exp(m_slant_depth_near(l)) * ((1.0e+00 - std::exp(m_slant_depth_inc(l))))) / m_slant_depth_inc(l));
                } else {
                  x = (-(std::exp(m_slant_depth_near(l)) * ((1.0e+00 + (0.5e+00 * m_slant_depth_inc(l))))));
                }
                radiance(l, ir, id) = (radiance(l, ir, id) + (((((diff_planck(l, i) / pi)) * x) * frac_tau_i(l)) / ((1.0 - (omega(l, i) * phase_fnc(l, i, 1))))));
              } }
            }
          }
        }
        { const int _e37 = n_red_eigensystem;
        for (k = 1; k <= _e37; ++k) {
          { const int _e38 = n_list_down;
          for (ll = 1; ll <= _e38; ++ll) {
            l = list_down(ll);
            geom_integ_p(l) = ((((mu(l, k) / ((mu(l, k) - mu_v(l, id))))) * std::exp(m_slant_depth_near(l))) * ((std::exp((-(((tau(l, i) - tau_i(l))) / mu(l, k)))) - std::exp((m_slant_depth_inc(l) - (tau(l, i) / mu(l, k)))))));
            d_mu = (mu(l, k) + mu_v(l, id));
            eta = (eps_r / ((d_mu + fsign(sq_eps_r, d_mu))));
            x = (tau_i(l) / ((mu(l, k) * mu_v(l, id))));
            eta_nm = (1.0 - ((eta * x) * ((1.0 + ((0.5 * x) * d_mu)))));
            geom_integ_m(l) = ((((mu(l, k) / ((d_mu + eta)))) * std::exp(m_slant_depth_near(l))) * (((std::exp((-(tau_i(l) / mu(l, k)))) * eta_nm) - std::exp(m_slant_depth_inc(l)))));
          } }
          { const int _e39 = n_list_down;
          for (ll = 1; ll <= _e39; ++ll) {
            l = list_down(ll);
            weight_u(l, ir, id, k) = ((omega(l, i) * ls_sum_m(l, k)) * geom_integ_m(l));
            weight_u(l, ir, id, (k + n_red_eigensystem)) = ((omega(l, i) * ls_sum_p(l, k)) * geom_integ_p(l));
          } }
        } }
      }
      if ((isolir == ip_solar)) {
        { const int _e40 = n_profile;
        for (l = 1; l <= _e40; ++l) {
          radiance(l, ir, id) = (radiance(l, ir, id) + ((azim_factor(l, id) * weight_u(l, ir, id, k_sol(l))) * upm_c(l, k_sol(l))));
        } }
      } else if ((isolir == ip_infra_red)) {
        { const int _e41 = n_red_eigensystem;
        for (k = 1; k <= _e41; ++k) {
          { const int _e42 = n_profile;
          for (l = 1; l <= _e42; ++l) {
            radiance(l, ir, id) = (radiance(l, ir, id) + (azim_factor(l, id) * (((weight_u(l, ir, id, k) * upm_c(l, k)) + (weight_u(l, ir, id, (k + n_red_eigensystem)) * upm_c(l, (k + n_red_eigensystem)))))));
          } }
        } }
      }
    } }
  } }
}

}  // namespace lfric::physics
