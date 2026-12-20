// momentum_eqn (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/momentum_eqn.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/sublevs_mod.hpp"

namespace lfric::physics::cm {

// momentum_eqn (momentum_eqn.f90 lines 27-322)
void momentum_eqn(int n_points, int n_fields_tot, lg l_res_source, lg l_down, int n_points_env, int n_points_next, int n_points_res, int n_points_sublevs, lg* l_within_bl_p, float* layer_mass_step_p, float* sum_massflux_p, float* massflux_d_p, float* par_radius_p, float* q_tot_p, float* delta_t_p, float* nsq_dry_p, float* sublevs_p, int* i_next_p, int j_wex, float* env_k_winds_p, float* par_next_winds_p, float* par_w_drag_p, float* res_source_fields_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::three_over_eight;
  using comorph_constants_mod::half;
  using comorph_constants_mod::comorph_timestep;
  using comorph_constants_mod::drag_coef_par;
  using comorph_constants_mod::wavedrag_fac;
  using comorph_constants_mod::l_homog_conv_bl;
  using fields_type_mod::i_wind_u;
  using fields_type_mod::i_wind_v;
  using fields_type_mod::i_wind_w;
  using sublevs_mod::max_sublevs;
  using sublevs_mod::n_sublev_vars;
  using sublevs_mod::i_prev;
  using sublevs_mod::j_height;
  using sublevs_mod::j_env_w;
  V1<lg> l_within_bl{l_within_bl_p, 1};
  V1<float> layer_mass_step{layer_mass_step_p, 1};
  V1<float> sum_massflux{sum_massflux_p, 1};
  V1<float> massflux_d{massflux_d_p, 1};
  V1<float> par_radius{par_radius_p, 1};
  V1<float> q_tot{q_tot_p, 1};
  V1<float> delta_t{delta_t_p, 1};
  V1<float> nsq_dry{nsq_dry_p, 1};
  V3<float> sublevs{sublevs_p, 1, (n_points_sublevs), 1, (n_sublev_vars), 1, (max_sublevs)};
  V1<int> i_next{i_next_p, 1};
  V2<float> env_k_winds{env_k_winds_p, 1, (n_points_env), i_wind_u, (i_wind_w) - (i_wind_u) + 1};
  V2<float> par_next_winds{par_next_winds_p, 1, (n_points_next), i_wind_u, (i_wind_w) - (i_wind_u) + 1};
  V1<float> par_w_drag{par_w_drag_p, 1};
  V2<float> res_source_fields{res_source_fields_p, 1, (n_points_res), 1, (n_fields_tot)};
  [[maybe_unused]] A1<float> drag_fac(1, n_points);
  [[maybe_unused]] A1<float> reaction_term(1, n_points);
  [[maybe_unused]] A2<float> dwindp(1, n_points, i_wind_u, i_wind_v);
  [[maybe_unused]] A1<float> wind_ex(1, n_points);
  [[maybe_unused]] float alpha = uninit_value<float>();
  [[maybe_unused]] float interp = uninit_value<float>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] int i_lev = uninit_value<int>();
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    wind_ex(ic) = std::sqrt(((fipow(((par_next_winds(ic, i_wind_u) - env_k_winds(ic, i_wind_u))), 2) + fipow(((par_next_winds(ic, i_wind_v) - env_k_winds(ic, i_wind_v))), 2)) + fipow(((par_next_winds(ic, i_wind_w) - env_k_winds(ic, i_wind_w))), 2)));
    drag_fac(ic) = ((three_over_eight * drag_coef_par) / par_radius(ic));
    reaction_term(ic) = (one + ((sum_massflux(ic) * comorph_timestep) / layer_mass_step(ic)));
  } }
  if (l_homog_conv_bl) {
    { const int _e2 = n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      if (l_within_bl(ic)) reaction_term(ic) = one;
    } }
  }
  { const int _e3 = i_wind_v;
  for (i_field = i_wind_u; i_field <= _e3; ++i_field) {
    { const int _e4 = n_points;
    for (ic = 1; ic <= _e4; ++ic) {
      alpha = ((drag_fac(ic) * delta_t(ic)) * std::abs((env_k_winds(ic, i_field) - par_next_winds(ic, i_field))));
      dwindp(ic, i_field) = (-((alpha * ((par_next_winds(ic, i_field) - env_k_winds(ic, i_field)))) / ((one + (alpha * reaction_term(ic))))));
    } }
  } }
  { const int _e5 = i_wind_v;
  for (i_field = i_wind_u; i_field <= _e5; ++i_field) {
    { const int _e6 = n_points;
    for (ic = 1; ic <= _e6; ++ic) {
      par_next_winds(ic, i_field) = (par_next_winds(ic, i_field) + dwindp(ic, i_field));
    } }
  } }
  if ((l_res_source && (res_source_fields_p != nullptr))) {
    { const int _e7 = i_wind_v;
    for (i_field = i_wind_u; i_field <= _e7; ++i_field) {
      { const int _e8 = n_points;
      for (ic = 1; ic <= _e8; ++ic) {
        res_source_fields(ic, i_field) = (res_source_fields(ic, i_field) - ((dwindp(ic, i_field) * massflux_d(ic)) * ((one + q_tot(ic)))));
      } }
    } }
  }
  { const int _e9 = n_points;
  for (ic = 1; ic <= _e9; ++ic) {
    par_w_drag(ic) = ((drag_fac(ic) * half) * ((wind_ex(ic) + std::sqrt((fipow(wind_ex(ic), 2) + ((wavedrag_fac * fmax2(nsq_dry(ic), zero)) * fipow(par_radius(ic), 2)))))));
  } }
  if (l_down) {
    { const int _e10 = n_points;
    for (ic = 1; ic <= _e10; ++ic) {
      if ((par_next_winds(ic, i_wind_w) > env_k_winds(ic, i_wind_w))) {
        par_w_drag(ic) = zero;
      }
    } }
  } else {
    { const int _e11 = n_points;
    for (ic = 1; ic <= _e11; ++ic) {
      if ((par_next_winds(ic, i_wind_w) < env_k_winds(ic, i_wind_w))) {
        par_w_drag(ic) = zero;
      }
    } }
  }
  { const int _e12 = n_points;
  for (ic = 1; ic <= _e12; ++ic) {
    { const int _e13 = i_next(ic);
    for (i_lev = (i_prev + 1); i_lev <= _e13; ++i_lev) {
      interp = (((sublevs(ic, j_height, i_lev) - sublevs(ic, j_height, i_prev))) / ((sublevs(ic, j_height, i_next(ic)) - sublevs(ic, j_height, i_prev))));
      sublevs(ic, j_wex, i_lev) = (((((one - interp)) * ((sublevs(ic, j_env_w, i_prev) + sublevs(ic, j_wex, i_prev)))) + (interp * par_next_winds(ic, i_wind_w))) - sublevs(ic, j_env_w, i_lev));
    } }
  } }
  return;
}

}  // namespace lfric::physics::cm
