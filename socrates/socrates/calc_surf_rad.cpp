// calc_surf_rad (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/calc_surf_rad.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/rad_ccf.hpp"

namespace lfric::physics {

// calc_surf_rad (calc_surf_rad.f90 lines 41-456)
void calc_surf_rad(int n_profile, int n_layer, double* tau_p, int ms, int ls_trunc, double euler_factor, int isolir, double* i_direct_surf_p, double* mu_0_p, double* d_planck_flux_surface_p, int n_brdf_basis_fnc, int ls_brdf_trunc, double* f_brdf_p, double* rho_alb_p, double* brdf_sol_p, double* brdf_hemi_p, double* cgk_p, int n_viewing_level, int* i_rad_layer_p, double* frac_rad_layer_p, int n_direction, double* mu_v_p, double* up_lm_p, double* azim_factor_p, int n_red_eigensystem, double* eig_vec_p, double* theta_p, double* source_base_p, double* radiance_p, double* weight_u_p, int nd_profile, int nd_layer, int nd_direction, int nd_viewing_level, int nd_red_eigensystem, int nd_max_order, int nd_brdf_basis_fnc, int nd_brdf_trunc) {
  using rad_pcf::ip_solar;
  using rad_pcf::ip_infra_red;
  using rad_ccf::pi;
  Fa<double, 2> tau(tau_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> i_direct_surf(i_direct_surf_p, 1, nd_profile);
  Fa<double, 1> mu_0(mu_0_p, 1, nd_profile);
  Fa<double, 1> d_planck_flux_surface(d_planck_flux_surface_p, 1, nd_profile);
  Fa<double, 4> f_brdf(f_brdf_p, 1, nd_brdf_basis_fnc, 0, (nd_brdf_trunc / 2), 0, (nd_brdf_trunc / 2), 0, nd_brdf_trunc);
  Fa<double, 2> rho_alb(rho_alb_p, 1, nd_profile, 1, nd_brdf_basis_fnc);
  Fa<double, 3> brdf_sol(brdf_sol_p, 1, nd_profile, 1, nd_brdf_basis_fnc, 1, nd_direction);
  Fa<double, 3> brdf_hemi(brdf_hemi_p, 1, nd_profile, 1, nd_brdf_basis_fnc, 1, nd_direction);
  Fa<double, 2> cgk(cgk_p, 1, ((nd_brdf_trunc / 2) + 1), 1, nd_max_order);
  Fa<int, 1> i_rad_layer(i_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 1> frac_rad_layer(frac_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 2> mu_v(mu_v_p, 1, nd_profile, 1, nd_direction);
  Fa<double, 3> up_lm(up_lm_p, 1, nd_profile, 1, (nd_max_order + 1), 1, nd_direction);
  Fa<double, 2> azim_factor(azim_factor_p, 1, nd_profile, 1, nd_direction);
  Fa<double, 3> eig_vec(eig_vec_p, 1, nd_profile, 1, (2 * nd_red_eigensystem), 1, nd_red_eigensystem);
  Fa<double, 2> theta(theta_p, 1, nd_profile, 1, nd_red_eigensystem);
  Fa<double, 2> source_base(source_base_p, 1, nd_profile, 1, ((ls_trunc + 1) - ms));
  Fa<double, 3> radiance(radiance_p, 1, nd_profile, 1, nd_viewing_level, 1, nd_direction);
  Fa<double, 4> weight_u(weight_u_p, 1, nd_profile, 1, nd_viewing_level, 1, nd_direction, 1, (2 * nd_red_eigensystem));
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "CALC_SURF_RAD";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ir = uninit_value<int>();
  [[maybe_unused]] int id = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] int ls = uninit_value<int>();
  [[maybe_unused]] int lsr = uninit_value<int>();
  [[maybe_unused]] int ls_d = uninit_value<int>();
  [[maybe_unused]] int lsr_d = uninit_value<int>();
  [[maybe_unused]] int ls_dd = uninit_value<int>();
  [[maybe_unused]] int lsr_dd = uninit_value<int>();
  [[maybe_unused]] int n_list_up = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> list_up; list_up.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> trans; trans.allocate(1, nd_profile);
  [[maybe_unused]] double x = uninit_value<double>();
  [[maybe_unused]] Fal<double, 1> xy; xy.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 2> ryx; ryx.allocate(1, nd_profile, 1, ((ls_trunc - ms) + 1));
  [[maybe_unused]] Fal<double, 2> rvyx_m; rvyx_m.allocate(1, nd_profile, 1, nd_red_eigensystem);
  [[maybe_unused]] Fal<double, 2> rvyx_p; rvyx_p.allocate(1, nd_profile, 1, nd_red_eigensystem);
  [[maybe_unused]] Fal<double, 1> rsyx; rsyx.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> brdf_full; brdf_full.allocate(1, nd_profile);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_direction;
  for (id = 1; id <= _e1; ++id) {
    n_list_up = 0;
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      if ((mu_v(l, id) > 0.0e+00)) {
        n_list_up = (n_list_up + 1);
        list_up(n_list_up) = l;
      }
    } }
    if ((ms <= (ls_brdf_trunc - (ms % 2)))) {
      { const int _e3 = n_brdf_basis_fnc;
      for (j = 1; j <= _e3; ++j) {
        { const int _e4 = ls_trunc;
        for (ls = ms; ls <= _e4; ++ls) {
          lsr = ((ls - ms) + 1);
          { const int _e5 = (ls_brdf_trunc - (ms % 2)); const int _s6 = 2;
          for (ls_d = ms; _s6 > 0 ? ls_d <= _e5 : ls_d >= _e5; ls_d += _s6) {
            lsr_d = ((ls_d - ms) + 1);
            x = 0.0e+00;
            { const int _e7 = (ls_brdf_trunc - (ms % 2)); const int _s8 = 2;
            for (ls_dd = ms; _s8 > 0 ? ls_dd <= _e7 : ls_dd >= _e7; ls_dd += _s8) {
              lsr_dd = ((ls_dd - ms) + 1);
              x = (x - (cgk((((lsr_dd + 1)) / 2), lsr) * f_brdf(j, ls_d, ls_dd, ms)));
            } }
            if ((ls_d == ms)) {
              { const int _e9 = n_profile;
              for (l = 1; l <= _e9; ++l) {
                xy(l) = (x * up_lm(l, lsr_d, id));
              } }
            } else {
              { const int _e10 = n_profile;
              for (l = 1; l <= _e10; ++l) {
                xy(l) = (xy(l) + (x * up_lm(l, lsr_d, id)));
              } }
            }
          } }
          if ((j == 1)) {
            { const int _e11 = n_profile;
            for (l = 1; l <= _e11; ++l) {
              ryx(l, lsr) = (rho_alb(l, 1) * xy(l));
            } }
          } else {
            { const int _e12 = n_profile;
            for (l = 1; l <= _e12; ++l) {
              ryx(l, lsr) = (ryx(l, lsr) + (rho_alb(l, j) * xy(l)));
            } }
          }
        } }
      } }
      { const int _e13 = n_red_eigensystem;
      for (k = 1; k <= _e13; ++k) {
        { const int _e14 = n_profile;
        for (l = 1; l <= _e14; ++l) {
          x = ((euler_factor * ryx(l, ((ls_trunc - ms) + 1))) * eig_vec(l, ((ls_trunc - ms) + 1), k));
          rvyx_m(l, k) = x;
          rvyx_p(l, k) = x;
        } }
        { const int _e15 = 1; const int _s16 = (-1);
        for (lsr = (ls_trunc - ms); _s16 > 0 ? lsr <= _e15 : lsr >= _e15; lsr += _s16) {
          { const int _e17 = n_profile;
          for (l = 1; l <= _e17; ++l) {
            x = (ryx(l, lsr) * eig_vec(l, lsr, k));
            rvyx_m(l, k) = (rvyx_m(l, k) + (x * static_cast<double>((1 - (2 * ((lsr - 1) % 2))))));
            rvyx_p(l, k) = (rvyx_p(l, k) + x);
          } }
        } }
        { const int _e18 = n_profile;
        for (l = 1; l <= _e18; ++l) {
          rvyx_m(l, k) = (rvyx_m(l, k) * theta(l, k));
        } }
      } }
      { const int _e19 = n_profile;
      for (l = 1; l <= _e19; ++l) {
        rsyx(l) = ((euler_factor * ryx(l, ((ls_trunc - ms) + 1))) * source_base(l, ((ls_trunc - ms) + 1)));
      } }
      { const int _e20 = 1; const int _s21 = (-1);
      for (lsr = (ls_trunc - ms); _s21 > 0 ? lsr <= _e20 : lsr >= _e20; lsr += _s21) {
        { const int _e22 = n_profile;
        for (l = 1; l <= _e22; ++l) {
          rsyx(l) = (rsyx(l) + (ryx(l, lsr) * source_base(l, lsr)));
        } }
      } }
    }
    { const int _e23 = n_viewing_level;
    for (ir = 1; ir <= _e23; ++ir) {
      { const int _e24 = n_list_up;
      for (ll = 1; ll <= _e24; ++ll) {
        l = list_up(ll);
        trans(l) = (((1.0e+00 - frac_rad_layer(ir))) * tau(l, i_rad_layer(ir)));
      } }
      { const int _e25 = n_layer;
      for (i = (i_rad_layer(ir) + 1); i <= _e25; ++i) {
        { const int _e26 = n_list_up;
        for (ll = 1; ll <= _e26; ++ll) {
          l = list_up(ll);
          trans(l) = (trans(l) + tau(l, i));
        } }
      } }
      { const int _e27 = n_list_up;
      for (ll = 1; ll <= _e27; ++ll) {
        l = list_up(ll);
        trans(l) = std::exp((-(trans(l) / mu_v(l, id))));
      } }
      if ((ms <= (ls_brdf_trunc - (ms % 2)))) {
        { const int _e28 = n_list_up;
        for (ll = 1; ll <= _e28; ++ll) {
          l = list_up(ll);
          radiance(l, ir, id) = (radiance(l, ir, id) + ((trans(l) * rsyx(l)) * azim_factor(l, id)));
        } }
        { const int _e29 = n_red_eigensystem;
        for (k = 1; k <= _e29; ++k) {
          { const int _e30 = n_list_up;
          for (ll = 1; ll <= _e30; ++ll) {
            l = list_up(ll);
            weight_u(l, ir, id, k) = (weight_u(l, ir, id, k) + (trans(l) * rvyx_m(l, k)));
            weight_u(l, ir, id, (k + n_red_eigensystem)) = (weight_u(l, ir, id, (k + n_red_eigensystem)) + (trans(l) * rvyx_p(l, k)));
          } }
        } }
      }
      if ((ms == 0)) {
        if ((isolir == ip_solar)) {
          { const int _e31 = n_list_up;
          for (ll = 1; ll <= _e31; ++ll) {
            l = list_up(ll);
            brdf_full(l) = (rho_alb(l, 1) * brdf_sol(l, 1, id));
          } }
          { const int _e32 = n_brdf_basis_fnc;
          for (j = 2; j <= _e32; ++j) {
            { const int _e33 = n_list_up;
            for (ll = 1; ll <= _e33; ++ll) {
              l = list_up(ll);
              brdf_full(l) = (brdf_full(l) + (rho_alb(l, j) * brdf_sol(l, j, id)));
            } }
          } }
          { const int _e34 = n_list_up;
          for (ll = 1; ll <= _e34; ++ll) {
            l = list_up(ll);
            radiance(l, ir, id) = (radiance(l, ir, id) + (((trans(l) * i_direct_surf(l)) * mu_0(l)) * brdf_full(l)));
          } }
        } else if ((isolir == ip_infra_red)) {
          { const int _e35 = n_list_up;
          for (ll = 1; ll <= _e35; ++ll) {
            l = list_up(ll);
            brdf_full(l) = (rho_alb(l, 1) * brdf_hemi(l, 1, id));
          } }
          { const int _e36 = n_brdf_basis_fnc;
          for (j = 2; j <= _e36; ++j) {
            { const int _e37 = n_list_up;
            for (ll = 1; ll <= _e37; ++ll) {
              l = list_up(ll);
              brdf_full(l) = (brdf_full(l) + (rho_alb(l, j) * brdf_hemi(l, j, id)));
            } }
          } }
          { const int _e38 = n_list_up;
          for (ll = 1; ll <= _e38; ++ll) {
            l = list_up(ll);
            radiance(l, ir, id) = (radiance(l, ir, id) + (((trans(l) * ((1.0e+00 - brdf_full(l)))) * d_planck_flux_surface(l)) / pi));
          } }
        }
      }
    } }
  } }
}

}  // namespace lfric::physics
