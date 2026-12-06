// solver_triple (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/solver_triple.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// solver_triple (solver_triple.f90 lines 31-523)
void solver_triple(int n_profile, int n_layer, int n_cloud_top, double* t_p, double* r_p, double* s_down_p, double* s_up_p, double* t_strat_p, double* r_strat_p, double* s_down_strat_p, double* s_up_strat_p, double* t_conv_p, double* r_conv_p, double* s_down_conv_p, double* s_up_conv_p, double* v11_p, double* v12_p, double* v13_p, double* v21_p, double* v22_p, double* v23_p, double* v31_p, double* v32_p, double* v33_p, double* u11_p, double* u12_p, double* u13_p, double* u21_p, double* u22_p, double* u23_p, double* u31_p, double* u32_p, double* u33_p, double* flux_inc_down_p, double* source_ground_free_p, double* source_ground_strat_p, double* source_ground_conv_p, double* albedo_surface_diff_p, double* flux_total_p, int nd_profile, int nd_layer, int id_ct) {
  Fa<double, 2> t(t_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> r(r_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_down(s_down_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_up(s_up_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> t_strat(t_strat_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> r_strat(r_strat_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_down_strat(s_down_strat_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_up_strat(s_up_strat_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> t_conv(t_conv_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> r_conv(r_conv_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_down_conv(s_down_conv_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_up_conv(s_up_conv_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> v11(v11_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> v12(v12_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> v13(v13_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> v21(v21_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> v22(v22_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> v23(v23_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> v31(v31_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> v32(v32_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> v33(v33_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> u11(u11_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> u12(u12_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> u13(u13_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> u21(u21_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> u22(u22_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> u23(u23_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> u31(u31_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> u32(u32_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> u33(u33_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 1> flux_inc_down(flux_inc_down_p, 1, nd_profile);
  Fa<double, 1> source_ground_free(source_ground_free_p, 1, nd_profile);
  Fa<double, 1> source_ground_strat(source_ground_strat_p, 1, nd_profile);
  Fa<double, 1> source_ground_conv(source_ground_conv_p, 1, nd_profile);
  Fa<double, 1> albedo_surface_diff(albedo_surface_diff_p, 1, nd_profile);
  Fa<double, 2> flux_total(flux_total_p, 1, nd_profile, 1, ((2 * nd_layer) + 2));
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SOLVER_TRIPLE";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] Fal<double, 1> alpha11; alpha11.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> alpha12; alpha12.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> alpha13; alpha13.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> alpha21; alpha21.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> alpha22; alpha22.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> alpha23; alpha23.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> alpha31; alpha31.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> alpha32; alpha32.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> alpha33; alpha33.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> g1; g1.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> g2; g2.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> g3; g3.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 2> gamma11; gamma11.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> gamma12; gamma12.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> gamma13; gamma13.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> gamma21; gamma21.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> gamma22; gamma22.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> gamma23; gamma23.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> gamma31; gamma31.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> gamma32; gamma32.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> gamma33; gamma33.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> beta11_inv; beta11_inv.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> beta21; beta21.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> beta22_inv; beta22_inv.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> beta31; beta31.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> beta32; beta32.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> beta33_inv; beta33_inv.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> h1; h1.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> h2; h2.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> h3; h3.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] double theta11 = uninit_value<double>();
  [[maybe_unused]] double theta12 = uninit_value<double>();
  [[maybe_unused]] double theta13 = uninit_value<double>();
  [[maybe_unused]] double theta21 = uninit_value<double>();
  [[maybe_unused]] double theta22 = uninit_value<double>();
  [[maybe_unused]] double theta23 = uninit_value<double>();
  [[maybe_unused]] double theta31 = uninit_value<double>();
  [[maybe_unused]] double theta32 = uninit_value<double>();
  [[maybe_unused]] double theta33 = uninit_value<double>();
  [[maybe_unused]] double lambda3 = uninit_value<double>();
  [[maybe_unused]] double lambda2 = uninit_value<double>();
  [[maybe_unused]] double lambda1 = uninit_value<double>();
  [[maybe_unused]] double lambda = uninit_value<double>();
  [[maybe_unused]] double dum1 = uninit_value<double>();
  [[maybe_unused]] double dum2 = uninit_value<double>();
  [[maybe_unused]] double dum3 = uninit_value<double>();
  [[maybe_unused]] Fal<double, 1> flux_down_1; flux_down_1.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> flux_down_2; flux_down_2.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> flux_down_3; flux_down_3.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> flux_up_1; flux_up_1.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> flux_up_2; flux_up_2.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> flux_up_3; flux_up_3.allocate(1, nd_profile);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = 1; const int _s2 = (-1);
  for (i = (n_layer + 1); _s2 > 0 ? i <= _e1 : i >= _e1; i += _s2) {
    if (((i < (n_layer + 1)) && (i >= n_cloud_top))) {
      { const int _e3 = n_profile;
      for (l = 1; l <= _e3; ++l) {
        theta11 = (((alpha11(l) * v11(l, i)) + (alpha12(l) * v21(l, i))) + (alpha13(l) * v31(l, i)));
        theta12 = (((alpha11(l) * v12(l, i)) + (alpha12(l) * v22(l, i))) + (alpha13(l) * v32(l, i)));
        theta13 = (((alpha11(l) * v13(l, i)) + (alpha12(l) * v23(l, i))) + (alpha13(l) * v33(l, i)));
        theta21 = (((alpha21(l) * v11(l, i)) + (alpha22(l) * v21(l, i))) + (alpha23(l) * v31(l, i)));
        theta22 = (((alpha21(l) * v12(l, i)) + (alpha22(l) * v22(l, i))) + (alpha23(l) * v32(l, i)));
        theta23 = (((alpha21(l) * v13(l, i)) + (alpha22(l) * v23(l, i))) + (alpha23(l) * v33(l, i)));
        theta31 = (((alpha31(l) * v11(l, i)) + (alpha32(l) * v21(l, i))) + (alpha33(l) * v31(l, i)));
        theta32 = (((alpha31(l) * v12(l, i)) + (alpha32(l) * v22(l, i))) + (alpha33(l) * v32(l, i)));
        theta33 = (((alpha31(l) * v13(l, i)) + (alpha32(l) * v23(l, i))) + (alpha33(l) * v33(l, i)));
        beta31(l, i) = (-(theta31 * r(l, i)));
        beta32(l, i) = (-(theta32 * r_strat(l, i)));
        beta33_inv(l, i) = (1.0e+00 / ((1.0e+00 - (theta33 * r_conv(l, i)))));
        gamma31(l, i) = (theta31 * t(l, i));
        gamma32(l, i) = (theta32 * t_strat(l, i));
        gamma33(l, i) = (theta33 * t_conv(l, i));
        h3(l, i) = (((g3(l) + (theta31 * s_down(l, i))) + (theta32 * s_down_strat(l, i))) + (theta33 * s_down_conv(l, i)));
        lambda3 = ((theta23 * r_conv(l, i)) * beta33_inv(l, i));
        beta22_inv(l, i) = (1.0e+00 / (((1.0e+00 - (theta22 * r_strat(l, i))) + (lambda3 * beta32(l, i)))));
        beta21(l, i) = ((-(theta21 * r(l, i))) + (lambda3 * beta31(l, i)));
        gamma21(l, i) = ((theta21 * t(l, i)) + (lambda3 * gamma31(l, i)));
        gamma22(l, i) = ((theta22 * t_strat(l, i)) + (lambda3 * gamma32(l, i)));
        gamma23(l, i) = ((theta23 * t_conv(l, i)) + (lambda3 * gamma33(l, i)));
        h2(l, i) = ((((g2(l) + (theta21 * s_down(l, i))) + (theta22 * s_down_strat(l, i))) + (theta23 * s_down_conv(l, i))) + (lambda3 * h3(l, i)));
        lambda3 = ((theta13 * r_conv(l, i)) * beta33_inv(l, i));
        lambda2 = ((((theta12 * r_strat(l, i)) - (lambda3 * beta32(l, i)))) * beta22_inv(l, i));
        beta11_inv(l, i) = (1.0e+00 / ((((1.0e+00 - (theta11 * r(l, i))) + (lambda3 * beta31(l, i))) + (lambda2 * beta21(l, i)))));
        gamma11(l, i) = (((theta11 * t(l, i)) + (lambda3 * gamma31(l, i))) + (lambda2 * gamma21(l, i)));
        gamma12(l, i) = (((theta12 * t_strat(l, i)) + (lambda3 * gamma32(l, i))) + (lambda2 * gamma22(l, i)));
        gamma13(l, i) = (((theta13 * t_conv(l, i)) + (lambda3 * gamma33(l, i))) + (lambda2 * gamma23(l, i)));
        h1(l, i) = (((((g1(l) + (theta11 * s_down(l, i))) + (theta12 * s_down_strat(l, i))) + (theta13 * s_down_conv(l, i))) + (lambda3 * h3(l, i))) + (lambda2 * h2(l, i)));
        lambda3 = ((u33(l, (i - 1)) * t_conv(l, i)) * beta33_inv(l, i));
        lambda2 = ((((u32(l, (i - 1)) * t_strat(l, i)) + (lambda3 * beta32(l, i)))) * beta22_inv(l, i));
        lambda1 = (((((u31(l, (i - 1)) * t(l, i)) + (lambda3 * beta31(l, i))) + (lambda2 * beta21(l, i)))) * beta11_inv(l, i));
        alpha31(l) = ((((u31(l, (i - 1)) * r(l, i)) + (lambda3 * gamma31(l, i))) + (lambda2 * gamma21(l, i))) + (lambda1 * gamma11(l, i)));
        alpha32(l) = ((((u32(l, (i - 1)) * r_strat(l, i)) + (lambda3 * gamma32(l, i))) + (lambda2 * gamma22(l, i))) + (lambda1 * gamma12(l, i)));
        alpha33(l) = ((((u33(l, (i - 1)) * r_conv(l, i)) + (lambda3 * gamma33(l, i))) + (lambda2 * gamma23(l, i))) + (lambda1 * gamma13(l, i)));
        g3(l) = ((((((u31(l, (i - 1)) * s_up(l, i)) + (u32(l, (i - 1)) * s_up_strat(l, i))) + (u33(l, (i - 1)) * s_up_conv(l, i))) + (lambda3 * h3(l, i))) + (lambda2 * h2(l, i))) + (lambda1 * h1(l, i)));
        lambda3 = ((u23(l, (i - 1)) * t_conv(l, i)) * beta33_inv(l, i));
        lambda2 = ((((u22(l, (i - 1)) * t_strat(l, i)) + (lambda3 * beta32(l, i)))) * beta22_inv(l, i));
        lambda1 = (((((u21(l, (i - 1)) * t(l, i)) + (lambda3 * beta31(l, i))) + (lambda2 * beta21(l, i)))) * beta11_inv(l, i));
        alpha21(l) = ((((u21(l, (i - 1)) * r(l, i)) + (lambda3 * gamma31(l, i))) + (lambda2 * gamma21(l, i))) + (lambda1 * gamma11(l, i)));
        alpha22(l) = ((((u22(l, (i - 1)) * r_strat(l, i)) + (lambda3 * gamma32(l, i))) + (lambda2 * gamma22(l, i))) + (lambda1 * gamma12(l, i)));
        alpha23(l) = ((((u23(l, (i - 1)) * r_conv(l, i)) + (lambda3 * gamma33(l, i))) + (lambda2 * gamma23(l, i))) + (lambda1 * gamma13(l, i)));
        g2(l) = ((((((u21(l, (i - 1)) * s_up(l, i)) + (u22(l, (i - 1)) * s_up_strat(l, i))) + (u23(l, (i - 1)) * s_up_conv(l, i))) + (lambda3 * h3(l, i))) + (lambda2 * h2(l, i))) + (lambda1 * h1(l, i)));
        lambda3 = ((u13(l, (i - 1)) * t_conv(l, i)) * beta33_inv(l, i));
        lambda2 = ((((u12(l, (i - 1)) * t_strat(l, i)) + (lambda3 * beta32(l, i)))) * beta22_inv(l, i));
        lambda1 = (((((u11(l, (i - 1)) * t(l, i)) + (lambda3 * beta31(l, i))) + (lambda2 * beta21(l, i)))) * beta11_inv(l, i));
        alpha11(l) = ((((u11(l, (i - 1)) * r(l, i)) + (lambda3 * gamma31(l, i))) + (lambda2 * gamma21(l, i))) + (lambda1 * gamma11(l, i)));
        alpha12(l) = ((((u12(l, (i - 1)) * r_strat(l, i)) + (lambda3 * gamma32(l, i))) + (lambda2 * gamma22(l, i))) + (lambda1 * gamma12(l, i)));
        alpha13(l) = ((((u13(l, (i - 1)) * r_conv(l, i)) + (lambda3 * gamma33(l, i))) + (lambda2 * gamma23(l, i))) + (lambda1 * gamma13(l, i)));
        g1(l) = ((((((u11(l, (i - 1)) * s_up(l, i)) + (u12(l, (i - 1)) * s_up_strat(l, i))) + (u13(l, (i - 1)) * s_up_conv(l, i))) + (lambda3 * h3(l, i))) + (lambda2 * h2(l, i))) + (lambda1 * h1(l, i)));
      } }
    } else if ((i < (n_cloud_top - 1))) {
      { const int _e4 = n_profile;
      for (l = 1; l <= _e4; ++l) {
        beta11_inv(l, i) = (1.0e+00 / ((1.0e+00 - (alpha11(l) * r(l, i)))));
        gamma11(l, i) = (alpha11(l) * t(l, i));
        h1(l, i) = (g1(l) + (alpha11(l) * s_down(l, i)));
        lambda1 = (t(l, i) * beta11_inv(l, i));
        alpha11(l) = (r(l, i) + (lambda1 * gamma11(l, i)));
        g1(l) = (s_up(l, i) + (lambda1 * h1(l, i)));
      } }
    } else if ((i == (n_cloud_top - 1))) {
      { const int _e5 = n_profile;
      for (l = 1; l <= _e5; ++l) {
        if ((n_cloud_top < n_layer)) {
          theta11 = (((alpha11(l) * v11(l, i)) + (alpha12(l) * v21(l, i))) + (alpha13(l) * v31(l, i)));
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
        alpha12(l) = 0.0e+00;
        alpha13(l) = 0.0e+00;
        alpha21(l) = 0.0e+00;
        alpha22(l) = albedo_surface_diff(l);
        alpha23(l) = 0.0e+00;
        alpha31(l) = 0.0e+00;
        alpha32(l) = 0.0e+00;
        alpha33(l) = albedo_surface_diff(l);
        g1(l) = source_ground_free(l);
        g2(l) = source_ground_strat(l);
        g3(l) = source_ground_conv(l);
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
      flux_total(l, 1) = (g1(l) + (flux_inc_down(l) * ((((v11(l, 0) * alpha11(l)) + (v21(l, 0) * alpha12(l))) + (v31(l, 0) * alpha13(l))))));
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
        dum3 = flux_down_3(l);
        flux_down_1(l) = (((v11(l, (i - 1)) * dum1) + (v12(l, (i - 1)) * dum2)) + (v13(l, (i - 1)) * dum3));
        flux_down_2(l) = (((v21(l, (i - 1)) * dum1) + (v22(l, (i - 1)) * dum2)) + (v23(l, (i - 1)) * dum3));
        flux_down_3(l) = (((v31(l, (i - 1)) * dum1) + (v32(l, (i - 1)) * dum2)) + (v33(l, (i - 1)) * dum3));
        flux_up_1(l) = ((((((gamma11(l, i) * flux_down_1(l)) + (gamma12(l, i) * flux_down_2(l))) + (gamma13(l, i) * flux_down_3(l))) + h1(l, i))) * beta11_inv(l, i));
        flux_up_2(l) = (((((((gamma21(l, i) * flux_down_1(l)) + (gamma22(l, i) * flux_down_2(l))) + (gamma23(l, i) * flux_down_3(l))) + h2(l, i)) - (beta21(l, i) * flux_up_1(l)))) * beta22_inv(l, i));
        flux_up_3(l) = ((((((((gamma31(l, i) * flux_down_1(l)) + (gamma32(l, i) * flux_down_2(l))) + (gamma33(l, i) * flux_down_3(l))) + h3(l, i)) - (beta31(l, i) * flux_up_1(l))) - (beta32(l, i) * flux_up_2(l)))) * beta33_inv(l, i));
        flux_down_1(l) = (((t(l, i) * flux_down_1(l)) + (r(l, i) * flux_up_1(l))) + s_down(l, i));
        flux_down_2(l) = (((t_strat(l, i) * flux_down_2(l)) + (r_strat(l, i) * flux_up_2(l))) + s_down_strat(l, i));
        flux_down_3(l) = (((t_conv(l, i) * flux_down_3(l)) + (r_conv(l, i) * flux_up_3(l))) + s_down_conv(l, i));
      } }
    } else {
      { const int _e14 = n_profile;
      for (l = 1; l <= _e14; ++l) {
        flux_down_1(l) = (v11(l, (i - 1)) * flux_total(l, (2 * i)));
        flux_down_2(l) = (v21(l, (i - 1)) * flux_total(l, (2 * i)));
        flux_down_3(l) = (v31(l, (i - 1)) * flux_total(l, (2 * i)));
        flux_up_1(l) = ((((((gamma11(l, i) * flux_down_1(l)) + (gamma12(l, i) * flux_down_2(l))) + (gamma13(l, i) * flux_down_3(l))) + h1(l, i))) * beta11_inv(l, i));
        flux_up_2(l) = (((((((gamma21(l, i) * flux_down_1(l)) + (gamma22(l, i) * flux_down_2(l))) + (gamma23(l, i) * flux_down_3(l))) + h2(l, i)) - (beta21(l, i) * flux_up_1(l)))) * beta22_inv(l, i));
        flux_up_3(l) = ((((((((gamma31(l, i) * flux_down_1(l)) + (gamma32(l, i) * flux_down_2(l))) + (gamma33(l, i) * flux_down_3(l))) + h3(l, i)) - (beta31(l, i) * flux_up_1(l))) - (beta32(l, i) * flux_up_2(l)))) * beta33_inv(l, i));
        flux_down_1(l) = (((t(l, i) * flux_down_1(l)) + (r(l, i) * flux_up_1(l))) + s_down(l, i));
        flux_down_2(l) = (((t_strat(l, i) * flux_down_2(l)) + (r_strat(l, i) * flux_up_2(l))) + s_down_strat(l, i));
        flux_down_3(l) = (((t_conv(l, i) * flux_down_3(l)) + (r_conv(l, i) * flux_up_3(l))) + s_down_conv(l, i));
      } }
    }
    { const int _e15 = n_profile;
    for (l = 1; l <= _e15; ++l) {
      flux_total(l, ((2 * i) + 1)) = ((flux_up_1(l) + flux_up_2(l)) + flux_up_3(l));
      flux_total(l, ((2 * i) + 2)) = ((flux_down_1(l) + flux_down_2(l)) + flux_down_3(l));
    } }
  } }
}

}  // namespace lfric::physics
