// mix_app_scat (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/mix_app_scat.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// mix_app_scat (mix_app_scat.f90 lines 32-261)
void mix_app_scat(int n_profile, int n_layer, int n_cloud_top, double* t_free_p, double* r_free_p, double* s_down_free_p, double* s_up_free_p, double* t_cloud_p, double* r_cloud_p, double* s_down_cloud_p, double* s_up_cloud_p, double* g_ff_p, double* g_fc_p, double* g_cf_p, double* g_cc_p, double* b_ff_p, double* b_fc_p, double* b_cf_p, double* b_cc_p, double* flux_inc_down_p, double* source_ground_p, double* albedo_surface_diff_p, double* flux_diffuse_p, int nd_profile, int nd_layer, int id_ct) {
  Fa<double, 2> t_free(t_free_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> r_free(r_free_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_down_free(s_down_free_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_up_free(s_up_free_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> t_cloud(t_cloud_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> r_cloud(r_cloud_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_down_cloud(s_down_cloud_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_up_cloud(s_up_cloud_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> g_ff(g_ff_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> g_fc(g_fc_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> g_cf(g_cf_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> g_cc(g_cc_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> b_ff(b_ff_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> b_fc(b_fc_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> b_cf(b_cf_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> b_cc(b_cc_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 1> flux_inc_down(flux_inc_down_p, 1, nd_profile);
  Fa<double, 1> source_ground(source_ground_p, 1, nd_profile);
  Fa<double, 1> albedo_surface_diff(albedo_surface_diff_p, 1, nd_profile);
  Fa<double, 2> flux_diffuse(flux_diffuse_p, 1, nd_profile, 1, ((2 * nd_layer) + 2));
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "MIX_APP_SCAT";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> flux_down; flux_down.allocate(1, nd_profile, 0, nd_layer);
  [[maybe_unused]] Fal<double, 2> flux_down_cloud; flux_down_cloud.allocate(1, nd_profile, 0, nd_layer);
  [[maybe_unused]] Fal<double, 2> flux_up; flux_up.allocate(1, nd_profile, 0, nd_layer);
  [[maybe_unused]] Fal<double, 2> flux_up_cloud; flux_up_cloud.allocate(1, nd_profile, 0, nd_layer);
  [[maybe_unused]] double flux_propagated = uninit_value<double>();
  [[maybe_unused]] double flux_propagated_cloud = uninit_value<double>();
  [[maybe_unused]] Fal<double, 1> flux_cloud_top; flux_cloud_top.allocate(1, nd_profile);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_profile;
  for (l = 1; l <= _e1; ++l) {
    flux_down(l, 0) = flux_inc_down(l);
  } }
  { const int _e2 = (n_cloud_top - 1);
  for (i = 1; i <= _e2; ++i) {
    { const int _e3 = n_profile;
    for (l = 1; l <= _e3; ++l) {
      flux_down(l, i) = ((t_free(l, i) * flux_down(l, (i - 1))) + s_down_free(l, i));
    } }
  } }
  { const int _e4 = n_profile;
  for (l = 1; l <= _e4; ++l) {
    flux_cloud_top(l) = flux_down(l, (n_cloud_top - 1));
  } }
  { const int _e5 = n_profile;
  for (l = 1; l <= _e5; ++l) {
    flux_down(l, (n_cloud_top - 1)) = (g_ff(l, (n_cloud_top - 1)) * flux_cloud_top(l));
    flux_down_cloud(l, (n_cloud_top - 1)) = (g_fc(l, (n_cloud_top - 1)) * flux_cloud_top(l));
  } }
  { const int _e6 = (n_layer - 1);
  for (i = n_cloud_top; i <= _e6; ++i) {
    { const int _e7 = n_profile;
    for (l = 1; l <= _e7; ++l) {
      flux_propagated = ((t_free(l, i) * flux_down(l, (i - 1))) + s_down_free(l, i));
      flux_propagated_cloud = ((t_cloud(l, i) * flux_down_cloud(l, (i - 1))) + s_down_cloud(l, i));
      flux_down(l, i) = ((g_ff(l, i) * flux_propagated) + (g_cf(l, i) * flux_propagated_cloud));
      flux_down_cloud(l, i) = ((g_cc(l, i) * flux_propagated_cloud) + (g_fc(l, i) * flux_propagated));
    } }
  } }
  { const int _e8 = n_profile;
  for (l = 1; l <= _e8; ++l) {
    flux_down(l, n_layer) = ((t_free(l, n_layer) * flux_down(l, (n_layer - 1))) + s_down_free(l, n_layer));
    flux_down_cloud(l, n_layer) = ((t_cloud(l, n_layer) * flux_down_cloud(l, (n_layer - 1))) + s_down_cloud(l, n_layer));
    flux_up(l, n_layer) = ((albedo_surface_diff(l) * flux_down(l, n_layer)) + (b_ff(l, n_layer) * source_ground(l)));
    flux_up_cloud(l, n_layer) = ((albedo_surface_diff(l) * flux_down_cloud(l, n_layer)) + (b_cf(l, n_layer) * source_ground(l)));
  } }
  { const int _e9 = n_cloud_top; const int _s10 = (-1);
  for (i = n_layer; _s10 > 0 ? i <= _e9 : i >= _e9; i += _s10) {
    { const int _e11 = n_profile;
    for (l = 1; l <= _e11; ++l) {
      flux_propagated = (((t_free(l, i) * flux_up(l, i)) + s_up_free(l, i)) + (r_free(l, i) * flux_down(l, (i - 1))));
      flux_propagated_cloud = (((t_cloud(l, i) * flux_up_cloud(l, i)) + s_up_cloud(l, i)) + (r_cloud(l, i) * flux_down_cloud(l, (i - 1))));
      flux_up(l, (i - 1)) = ((b_ff(l, (i - 1)) * flux_propagated) + (b_fc(l, (i - 1)) * flux_propagated_cloud));
      flux_up_cloud(l, (i - 1)) = ((b_cc(l, (i - 1)) * flux_propagated_cloud) + (b_cf(l, (i - 1)) * flux_propagated));
    } }
  } }
  { const int _e12 = 1; const int _s13 = (-1);
  for (i = (n_cloud_top - 1); _s13 > 0 ? i <= _e12 : i >= _e12; i += _s13) {
    { const int _e14 = n_profile;
    for (l = 1; l <= _e14; ++l) {
      flux_up(l, (i - 1)) = (((t_free(l, i) * flux_up(l, i)) + s_up_free(l, i)) + (r_free(l, i) * flux_down(l, (i - 1))));
    } }
  } }
  { const int _e15 = (n_cloud_top - 2);
  for (i = 0; i <= _e15; ++i) {
    { const int _e16 = n_profile;
    for (l = 1; l <= _e16; ++l) {
      flux_diffuse(l, ((2 * i) + 1)) = flux_up(l, i);
      flux_diffuse(l, ((2 * i) + 2)) = flux_down(l, i);
    } }
  } }
  { const int _e17 = n_layer;
  for (i = (n_cloud_top - 1); i <= _e17; ++i) {
    { const int _e18 = n_profile;
    for (l = 1; l <= _e18; ++l) {
      flux_diffuse(l, ((2 * i) + 1)) = (flux_up(l, i) + flux_up_cloud(l, i));
      flux_diffuse(l, ((2 * i) + 2)) = (flux_down(l, i) + flux_down_cloud(l, i));
    } }
  } }
}

}  // namespace lfric::physics
