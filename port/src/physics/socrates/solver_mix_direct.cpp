// solver_mix_direct (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/solver_mix_direct.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// solver_mix_direct (solver_mix_direct.f90 lines 31-345)
void solver_mix_direct(int n_profile, int n_layer, int n_cloud_top, double* t_p, double* r_p, double* s_down_p, double* s_up_p, double* t_cloud_p, double* r_cloud_p, double* s_down_cloud_p, double* s_up_cloud_p, double* v11_p, double* v21_p, double* v12_p, double* v22_p, double* u11_p, double* u12_p, double* u21_p, double* u22_p, double* flux_inc_down_p, double* source_ground_free_p, double* source_ground_cloud_p, double* albedo_surface_diff_p, double* flux_total_p, int nd_profile, int nd_layer, int id_ct) {
  Fa<double, 2> t(t_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> r(r_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_down(s_down_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_up(s_up_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> t_cloud(t_cloud_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> r_cloud(r_cloud_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_down_cloud(s_down_cloud_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_up_cloud(s_up_cloud_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> v11(v11_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> v21(v21_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> v12(v12_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> v22(v22_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> u11(u11_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> u12(u12_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> u21(u21_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> u22(u22_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 1> flux_inc_down(flux_inc_down_p, 1, nd_profile);
  Fa<double, 1> source_ground_free(source_ground_free_p, 1, nd_profile);
  Fa<double, 1> source_ground_cloud(source_ground_cloud_p, 1, nd_profile);
  Fa<double, 1> albedo_surface_diff(albedo_surface_diff_p, 1, nd_profile);
  Fa<double, 2> flux_total(flux_total_p, 1, nd_profile, 1, ((2 * nd_layer) + 2));
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SOLVER_MIX_DIRECT";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] Fal<double, 1> alpha11; alpha11.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> alpha22; alpha22.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> alpha21; alpha21.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> alpha12; alpha12.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> g1; g1.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> g2; g2.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 2> gamma11; gamma11.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> gamma12; gamma12.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> gamma21; gamma21.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> gamma22; gamma22.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> beta11_inv; beta11_inv.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> beta21; beta21.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> beta22_inv; beta22_inv.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> h1; h1.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> h2; h2.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] double theta11 = uninit_value<double>();
  [[maybe_unused]] double theta12 = uninit_value<double>();
  [[maybe_unused]] double theta21 = uninit_value<double>();
  [[maybe_unused]] double theta22 = uninit_value<double>();
  [[maybe_unused]] double lambda = uninit_value<double>();
  [[maybe_unused]] double lambda_bar = uninit_value<double>();
  [[maybe_unused]] double dum1 = uninit_value<double>();
  [[maybe_unused]] double dum2 = uninit_value<double>();
  [[maybe_unused]] Fal<double, 1> flux_down_1; flux_down_1.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> flux_down_2; flux_down_2.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> flux_up_1; flux_up_1.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> flux_up_2; flux_up_2.allocate(1, nd_profile);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = 1; const int _s2 = (-1);
  for (i = (n_layer + 1); _s2 > 0 ? i <= _e1 : i >= _e1; i += _s2) {
    if (((i < (n_layer + 1)) && (i >= n_cloud_top))) {
      { const int _e3 = n_profile;
      for (l = 1; l <= _e3; ++l) {
        theta11 = ((alpha11(l) * v11(l, i)) + (alpha12(l) * v21(l, i)));
        theta12 = ((alpha11(l) * v12(l, i)) + (alpha12(l) * v22(l, i)));
        theta21 = ((alpha21(l) * v11(l, i)) + (alpha22(l) * v21(l, i)));
        theta22 = ((alpha21(l) * v12(l, i)) + (alpha22(l) * v22(l, i)));
        beta21(l, i) = (-(theta21 * r(l, i)));
        beta22_inv(l, i) = (1.0e+00 / ((1.0e+00 - (theta22 * r_cloud(l, i)))));
        gamma21(l, i) = (theta21 * t(l, i));
        gamma22(l, i) = (theta22 * t_cloud(l, i));
        h2(l, i) = ((g2(l) + (theta21 * s_down(l, i))) + (theta22 * s_down_cloud(l, i)));
        lambda = ((theta12 * r_cloud(l, i)) * beta22_inv(l, i));
        beta11_inv(l, i) = (1.0e+00 / (((1.0e+00 - (theta11 * r(l, i))) + (lambda * beta21(l, i)))));
        gamma11(l, i) = ((theta11 * t(l, i)) + (lambda * gamma21(l, i)));
        gamma12(l, i) = ((theta12 * t_cloud(l, i)) + (lambda * gamma22(l, i)));
        h1(l, i) = (((g1(l) + (theta11 * s_down(l, i))) + (theta12 * s_down_cloud(l, i))) + (lambda * h2(l, i)));
        lambda = ((u22(l, (i - 1)) * t_cloud(l, i)) * beta22_inv(l, i));
        lambda_bar = ((((u21(l, (i - 1)) * t(l, i)) + (lambda * beta21(l, i)))) * beta11_inv(l, i));
        alpha21(l) = (((u21(l, (i - 1)) * r(l, i)) + (lambda * gamma21(l, i))) + (lambda_bar * gamma11(l, i)));
        alpha22(l) = (((u22(l, (i - 1)) * r_cloud(l, i)) + (lambda * gamma22(l, i))) + (lambda_bar * gamma12(l, i)));
        g2(l) = ((((u21(l, (i - 1)) * s_up(l, i)) + (u22(l, (i - 1)) * s_up_cloud(l, i))) + (lambda * h2(l, i))) + (lambda_bar * h1(l, i)));
        lambda = ((u12(l, (i - 1)) * t_cloud(l, i)) * beta22_inv(l, i));
        lambda_bar = ((((u11(l, (i - 1)) * t(l, i)) + (lambda * beta21(l, i)))) * beta11_inv(l, i));
        alpha11(l) = (((u11(l, (i - 1)) * r(l, i)) + (lambda * gamma21(l, i))) + (lambda_bar * gamma11(l, i)));
        alpha12(l) = (((u12(l, (i - 1)) * r_cloud(l, i)) + (lambda * gamma22(l, i))) + (lambda_bar * gamma12(l, i)));
        g1(l) = ((((u11(l, (i - 1)) * s_up(l, i)) + (u12(l, (i - 1)) * s_up_cloud(l, i))) + (lambda * h2(l, i))) + (lambda_bar * h1(l, i)));
      } }
    } else if ((i < (n_cloud_top - 1))) {
      { const int _e4 = n_profile;
      for (l = 1; l <= _e4; ++l) {
        beta11_inv(l, i) = (1.0e+00 / ((1.0e+00 - (alpha11(l) * r(l, i)))));
        gamma11(l, i) = (alpha11(l) * t(l, i));
        h1(l, i) = (g1(l) + (alpha11(l) * s_down(l, i)));
        lambda = (t(l, i) * beta11_inv(l, i));
        alpha11(l) = (r(l, i) + (lambda * gamma11(l, i)));
        g1(l) = (s_up(l, i) + (lambda * h1(l, i)));
      } }
    } else if ((i == (n_cloud_top - 1))) {
      { const int _e5 = n_profile;
      for (l = 1; l <= _e5; ++l) {
        if ((n_cloud_top < n_layer)) {
          theta11 = ((alpha11(l) * v11(l, i)) + (alpha12(l) * v21(l, i)));
        } else {
          theta11 = alpha11(l);
        }
        beta11_inv(l, i) = (1.0e+00 / ((1.0e+00 - (theta11 * r(l, i)))));
        gamma11(l, i) = (theta11 * t(l, i));
        h1(l, i) = (g1(l) + (theta11 * s_down(l, i)));
        lambda = (t(l, i) * beta11_inv(l, i));
        alpha11(l) = (r(l, i) + (lambda * gamma11(l, i)));
        g1(l) = (s_up(l, i) + (lambda * h1(l, i)));
      } }
    } else if ((i == (n_layer + 1))) {
      { const int _e6 = n_profile;
      for (l = 1; l <= _e6; ++l) {
        alpha11(l) = albedo_surface_diff(l);
        alpha22(l) = albedo_surface_diff(l);
        alpha21(l) = 0.0e+00;
        alpha12(l) = 0.0e+00;
        g1(l) = source_ground_free(l);
        g2(l) = source_ground_cloud(l);
      } }
    }
  } }
  { const int _e7 = n_profile;
  for (l = 1; l <= _e7; ++l) {
    flux_total(l, 2) = flux_inc_down(l);
  } }
  if ((n_cloud_top > 1)) {
    { const int _e8 = n_profile;
    for (l = 1; l <= _e8; ++l) {
      flux_total(l, 1) = ((alpha11(l) * flux_total(l, 2)) + g1(l));
    } }
  } else {
    { const int _e9 = n_profile;
    for (l = 1; l <= _e9; ++l) {
      flux_total(l, 1) = (g1(l) + (flux_inc_down(l) * (((v11(l, 0) * alpha11(l)) + (v21(l, 0) * alpha12(l))))));
    } }
  }
  { const int _e10 = (n_cloud_top - 1);
  for (i = 1; i <= _e10; ++i) {
    { const int _e11 = n_profile;
    for (l = 1; l <= _e11; ++l) {
      flux_total(l, ((2 * i) + 1)) = ((((gamma11(l, i) * flux_total(l, (2 * i))) + h1(l, i))) * beta11_inv(l, i));
      flux_total(l, ((2 * i) + 2)) = (((t(l, i) * flux_total(l, (2 * i))) + (r(l, i) * flux_total(l, ((2 * i) + 1)))) + s_down(l, i));
    } }
  } }
  { const int _e12 = n_layer;
  for (i = n_cloud_top; i <= _e12; ++i) {
    if ((i > n_cloud_top)) {
      { const int _e13 = n_profile;
      for (l = 1; l <= _e13; ++l) {
        dum1 = flux_down_1(l);
        dum2 = flux_down_2(l);
        flux_down_1(l) = ((v11(l, (i - 1)) * dum1) + (v12(l, (i - 1)) * dum2));
        flux_down_2(l) = ((v21(l, (i - 1)) * dum1) + (v22(l, (i - 1)) * dum2));
        flux_up_1(l) = (((((gamma11(l, i) * flux_down_1(l)) + (gamma12(l, i) * flux_down_2(l))) + h1(l, i))) * beta11_inv(l, i));
        flux_up_2(l) = ((((((gamma21(l, i) * flux_down_1(l)) + (gamma22(l, i) * flux_down_2(l))) - (beta21(l, i) * flux_up_1(l))) + h2(l, i))) * beta22_inv(l, i));
        flux_down_1(l) = (((t(l, i) * flux_down_1(l)) + (r(l, i) * flux_up_1(l))) + s_down(l, i));
        flux_down_2(l) = (((t_cloud(l, i) * flux_down_2(l)) + (r_cloud(l, i) * flux_up_2(l))) + s_down_cloud(l, i));
      } }
    } else {
      { const int _e14 = n_profile;
      for (l = 1; l <= _e14; ++l) {
        flux_down_1(l) = (v11(l, (i - 1)) * flux_total(l, (2 * i)));
        flux_down_2(l) = (v21(l, (i - 1)) * flux_total(l, (2 * i)));
        flux_up_1(l) = (((((gamma11(l, i) * flux_down_1(l)) + (gamma12(l, i) * flux_down_2(l))) + h1(l, i))) * beta11_inv(l, i));
        flux_up_2(l) = ((((((gamma21(l, i) * flux_down_1(l)) + (gamma22(l, i) * flux_down_2(l))) + h2(l, i)) - (beta21(l, i) * flux_up_1(l)))) * beta22_inv(l, i));
        flux_down_1(l) = (((t(l, i) * flux_down_1(l)) + (r(l, i) * flux_up_1(l))) + s_down(l, i));
        flux_down_2(l) = (((t_cloud(l, i) * flux_down_2(l)) + (r_cloud(l, i) * flux_up_2(l))) + s_down_cloud(l, i));
      } }
    }
    { const int _e15 = n_profile;
    for (l = 1; l <= _e15; ++l) {
      flux_total(l, ((2 * i) + 1)) = (flux_up_1(l) + flux_up_2(l));
      flux_total(l, ((2 * i) + 2)) = (flux_down_1(l) + flux_down_2(l));
    } }
  } }
}

}  // namespace lfric::physics
