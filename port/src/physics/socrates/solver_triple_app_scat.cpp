// solver_triple_app_scat (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/solver_triple_app_scat.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// solver_triple_app_scat (solver_triple_app_scat.f90 lines 32-336)
void solver_triple_app_scat(int n_profile, int n_layer, int n_cloud_top, double* t_p, double* r_p, double* s_down_p, double* s_up_p, double* t_strat_p, double* r_strat_p, double* s_down_strat_p, double* s_up_strat_p, double* t_conv_p, double* r_conv_p, double* s_down_conv_p, double* s_up_conv_p, double* v11_p, double* v12_p, double* v13_p, double* v21_p, double* v22_p, double* v23_p, double* v31_p, double* v32_p, double* v33_p, double* u11_p, double* u12_p, double* u13_p, double* u21_p, double* u22_p, double* u23_p, double* u31_p, double* u32_p, double* u33_p, double* flux_inc_down_p, double* source_ground_free_p, double* source_ground_strat_p, double* source_ground_conv_p, double* albedo_surface_diff_p, double* flux_total_p, int nd_profile, int nd_layer, int id_ct) {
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
  const std::string routinename = "SOLVER_TRIPLE_APP_SCAT";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> flux_down_1; flux_down_1.allocate(1, nd_profile, 0, nd_layer);
  [[maybe_unused]] Fal<double, 2> flux_down_2; flux_down_2.allocate(1, nd_profile, 0, nd_layer);
  [[maybe_unused]] Fal<double, 2> flux_down_3; flux_down_3.allocate(1, nd_profile, 0, nd_layer);
  [[maybe_unused]] Fal<double, 2> flux_up_1; flux_up_1.allocate(1, nd_profile, 0, nd_layer);
  [[maybe_unused]] Fal<double, 2> flux_up_2; flux_up_2.allocate(1, nd_profile, 0, nd_layer);
  [[maybe_unused]] Fal<double, 2> flux_up_3; flux_up_3.allocate(1, nd_profile, 0, nd_layer);
  [[maybe_unused]] Fal<double, 1> flux_propag_1; flux_propag_1.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> flux_propag_2; flux_propag_2.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> flux_propag_3; flux_propag_3.allocate(1, nd_profile);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_profile;
  for (l = 1; l <= _e1; ++l) {
    flux_total(l, 2) = flux_inc_down(l);
  } }
  { const int _e2 = (n_cloud_top - 1);
  for (i = 1; i <= _e2; ++i) {
    { const int _e3 = n_profile;
    for (l = 1; l <= _e3; ++l) {
      flux_total(l, ((2 * i) + 2)) = ((t(l, i) * flux_total(l, (2 * i))) + s_down(l, i));
    } }
  } }
  i = (n_cloud_top - 1);
  { const int _e4 = n_profile;
  for (l = 1; l <= _e4; ++l) {
    flux_down_1(l, i) = (v11(l, i) * flux_total(l, ((2 * i) + 2)));
    flux_down_2(l, i) = (v21(l, i) * flux_total(l, ((2 * i) + 2)));
    flux_down_3(l, i) = (v31(l, i) * flux_total(l, ((2 * i) + 2)));
  } }
  { const int _e5 = (n_layer - 1);
  for (i = n_cloud_top; i <= _e5; ++i) {
    { const int _e6 = n_profile;
    for (l = 1; l <= _e6; ++l) {
      flux_propag_1(l) = ((t(l, i) * flux_down_1(l, (i - 1))) + s_down(l, i));
      flux_propag_2(l) = ((t_strat(l, i) * flux_down_2(l, (i - 1))) + s_down_strat(l, i));
      flux_propag_3(l) = ((t_conv(l, i) * flux_down_3(l, (i - 1))) + s_down_conv(l, i));
      flux_down_1(l, i) = (((v11(l, i) * flux_propag_1(l)) + (v12(l, i) * flux_propag_2(l))) + (v13(l, i) * flux_propag_3(l)));
      flux_down_2(l, i) = (((v21(l, i) * flux_propag_1(l)) + (v22(l, i) * flux_propag_2(l))) + (v23(l, i) * flux_propag_3(l)));
      flux_down_3(l, i) = (((v31(l, i) * flux_propag_1(l)) + (v32(l, i) * flux_propag_2(l))) + (v33(l, i) * flux_propag_3(l)));
    } }
  } }
  { const int _e7 = n_profile;
  for (l = 1; l <= _e7; ++l) {
    flux_down_1(l, n_layer) = ((t(l, n_layer) * flux_down_1(l, (n_layer - 1))) + s_down(l, n_layer));
    flux_down_2(l, n_layer) = ((t_strat(l, n_layer) * flux_down_2(l, (n_layer - 1))) + s_down_strat(l, n_layer));
    flux_down_3(l, n_layer) = ((t_conv(l, n_layer) * flux_down_3(l, (n_layer - 1))) + s_down_conv(l, n_layer));
    flux_up_1(l, n_layer) = ((albedo_surface_diff(l) * flux_down_1(l, n_layer)) + source_ground_free(l));
    flux_up_2(l, i) = ((albedo_surface_diff(l) * flux_down_2(l, n_layer)) + source_ground_strat(l));
    flux_up_3(l, i) = ((albedo_surface_diff(l) * flux_down_3(l, n_layer)) + source_ground_conv(l));
    flux_propag_1(l) = (((t(l, n_layer) * flux_up_1(l, n_layer)) + s_up(l, n_layer)) + (r(l, n_layer) * flux_down_1(l, (n_layer - 1))));
    flux_propag_2(l) = (((t_strat(l, n_layer) * flux_up_2(l, n_layer)) + s_up_strat(l, n_layer)) + (r_strat(l, n_layer) * flux_down_2(l, (n_layer - 1))));
    flux_propag_3(l) = (((t_conv(l, n_layer) * flux_up_3(l, n_layer)) + s_up_conv(l, n_layer)) + (r_conv(l, n_layer) * flux_down_3(l, (n_layer - 1))));
  } }
  { const int _e8 = n_cloud_top; const int _s9 = (-1);
  for (i = (n_layer - 1); _s9 > 0 ? i <= _e8 : i >= _e8; i += _s9) {
    { const int _e10 = n_profile;
    for (l = 1; l <= _e10; ++l) {
      flux_up_1(l, i) = (((u11(l, i) * flux_propag_1(l)) + (u12(l, i) * flux_propag_2(l))) + (u13(l, i) * flux_propag_3(l)));
      flux_up_2(l, i) = (((u21(l, i) * flux_propag_1(l)) + (u22(l, i) * flux_propag_2(l))) + (u23(l, i) * flux_propag_3(l)));
      flux_up_3(l, i) = (((u31(l, i) * flux_propag_1(l)) + (u32(l, i) * flux_propag_2(l))) + (u33(l, i) * flux_propag_3(l)));
      flux_propag_1(l) = (((t(l, i) * flux_up_1(l, i)) + s_up(l, i)) + (r(l, i) * flux_down_1(l, (i - 1))));
      flux_propag_2(l) = (((t_strat(l, i) * flux_up_2(l, i)) + s_up_strat(l, i)) + (r_strat(l, i) * flux_down_2(l, (i - 1))));
      flux_propag_3(l) = (((t_conv(l, i) * flux_up_3(l, i)) + s_up_conv(l, i)) + (r_conv(l, i) * flux_down_3(l, (i - 1))));
    } }
  } }
  i = (n_cloud_top - 1);
  { const int _e11 = n_profile;
  for (l = 1; l <= _e11; ++l) {
    flux_total(l, ((2 * i) + 1)) = ((flux_propag_1(l) + flux_propag_2(l)) + flux_propag_3(l));
  } }
  { const int _e12 = 1; const int _s13 = (-1);
  for (i = (n_cloud_top - 1); _s13 > 0 ? i <= _e12 : i >= _e12; i += _s13) {
    { const int _e14 = n_profile;
    for (l = 1; l <= _e14; ++l) {
      flux_total(l, ((2 * i) - 1)) = (((t(l, i) * flux_total(l, ((2 * i) + 1))) + (r(l, i) * flux_total(l, (2 * i)))) + s_up(l, i));
    } }
  } }
  { const int _e15 = n_layer;
  for (i = n_cloud_top; i <= _e15; ++i) {
    { const int _e16 = n_profile;
    for (l = 1; l <= _e16; ++l) {
      flux_total(l, ((2 * i) + 1)) = ((flux_up_1(l, i) + flux_up_2(l, i)) + flux_up_3(l, i));
      flux_total(l, ((2 * i) + 2)) = ((flux_down_1(l, i) + flux_down_2(l, i)) + flux_down_3(l, i));
    } }
  } }
}

}  // namespace lfric::physics
