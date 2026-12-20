// set_ent (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/set_ent.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/grid_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/parcel_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/dry_adiabat.hpp"
#include "science/physics_schemes/comorph/gen/calc_rho_dry.hpp"

namespace lfric::physics::cm {

// set_ent (set_ent.f90 lines 29-270)
void set_ent(int n_points, int n_fields_tot, int max_points, int n_points_diag, int n_diags_super, lg l_to_full_level, float max_ent_frac, float* par_conv_mean_fields_p, float* env_k_fields_p, float* grid_prev_super_p, float* grid_next_super_p, float* par_conv_super_p, lg* l_within_bl_p, float* core_mean_ratio_p, float* layer_mass_step_p, float* sum_massflux_p, float* ent_fields_p, float* ent_mass_d_p, float* core_ent_ratio_p, plume_model_diags_type& plume_model_diags, float* diags_super_p) {
  using comorph_constants_mod::min_float;
  using comorph_constants_mod::one;
  using comorph_constants_mod::ent_coef;
  using comorph_constants_mod::comorph_timestep;
  using comorph_constants_mod::core_ent_fac;
  using comorph_constants_mod::l_core_ent_cmr;
  using comorph_constants_mod::i_cfl_local;
  using comorph_constants_mod::i_cfl_local_all;
  using comorph_constants_mod::i_cfl_local_nobl;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_qc_first;
  using grid_type_mod::n_grid;
  using grid_type_mod::i_height;
  using grid_type_mod::i_pressure;
  using parcel_type_mod::n_par;
  using parcel_type_mod::i_massflux_d;
  using parcel_type_mod::i_radius;
  V2<float> par_conv_mean_fields{par_conv_mean_fields_p, 1, (max_points), 1, (n_fields_tot)};
  V2<float> env_k_fields{env_k_fields_p, 1, (max_points), 1, (n_fields_tot)};
  V2<float> grid_prev_super{grid_prev_super_p, 1, (max_points), 1, (n_grid)};
  V2<float> grid_next_super{grid_next_super_p, 1, (max_points), 1, (n_grid)};
  V2<float> par_conv_super{par_conv_super_p, 1, (max_points), 1, (n_par)};
  V1<lg> l_within_bl{l_within_bl_p, 1};
  V1<float> core_mean_ratio{core_mean_ratio_p, 1};
  V1<float> layer_mass_step{layer_mass_step_p, 1};
  V1<float> sum_massflux{sum_massflux_p, 1};
  V2<float> ent_fields{ent_fields_p, 1, (n_points), 1, (n_fields_tot)};
  V1<float> ent_mass_d{ent_mass_d_p, 1};
  V1<float> core_ent_ratio{core_ent_ratio_p, 1};
  V2<float> diags_super{diags_super_p, 1, (n_points_diag), 1, (n_diags_super)};
  [[maybe_unused]] A1<float> ent_rho_dry(1, n_points);
  [[maybe_unused]] A1<float> par_rho_dry(1, n_points);
  [[maybe_unused]] A1<float> max_ent(1, n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] int i_diag = uninit_value<int>();
  { const int _e1 = n_fields_tot;
  for (i_field = 1; i_field <= _e1; ++i_field) {
    { const int _e2 = n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      ent_fields(ic, i_field) = env_k_fields(ic, i_field);
    } }
  } }
  if (l_to_full_level) {
    dry_adiabat(n_points, n_points, &grid_next_super(1, i_pressure), &grid_prev_super(1, i_pressure), &ent_fields(1, i_q_vap), &ent_fields(1, i_qc_first), &ent_fields(1, i_temperature));
  }
  { const int _e3 = n_points;
  for (ic = 1; ic <= _e3; ++ic) {
    ent_mass_d(ic) = (ent_coef / par_conv_super(ic, i_radius));
  } }
  { const int _e4 = n_points;
  for (ic = 1; ic <= _e4; ++ic) {
    ent_mass_d(ic) = (ent_mass_d(ic) * std::abs((grid_next_super(ic, i_height) - grid_prev_super(ic, i_height))));
  } }
  calc_rho_dry(n_points, &ent_fields(1, i_temperature), &ent_fields(1, i_q_vap), &grid_prev_super(1, i_pressure), ptr(ent_rho_dry));
  calc_rho_dry(n_points, &par_conv_mean_fields(1, i_temperature), &par_conv_mean_fields(1, i_q_vap), &grid_prev_super(1, i_pressure), ptr(par_rho_dry));
  { const int _e5 = n_points;
  for (ic = 1; ic <= _e5; ++ic) {
    ent_mass_d(ic) = ((ent_mass_d(ic) * ((ent_rho_dry(ic) / par_rho_dry(ic)))) * par_conv_super(ic, i_massflux_d));
  } }
  if (l_core_ent_cmr) {
    { const int _e6 = n_points;
    for (ic = 1; ic <= _e6; ++ic) {
      core_ent_ratio(ic) = fmin2((core_ent_fac / core_mean_ratio(ic)), one);
    } }
  } else {
    throw std::runtime_error("set_ent: lines 208-210 not ported (not run in the BOMEX reference)");
  }
  { const int _e7 = n_points;
  for (ic = 1; ic <= _e7; ++ic) {
    max_ent(ic) = ((max_ent_frac * layer_mass_step(ic)) / comorph_timestep);
  } }
  { const int _e8 = n_points;
  for (ic = 1; ic <= _e8; ++ic) {
    max_ent(ic) = (max_ent(ic) * ((par_conv_super(ic, i_massflux_d) / fmax2(sum_massflux(ic), min_float))));
  } }
  { const auto _c9 = i_cfl_local;
  if (_c9 == i_cfl_local_all) {
    throw std::runtime_error("set_ent: lines 243-245 not ported (not run in the BOMEX reference)");
  }
  else if (_c9 == i_cfl_local_nobl) {
    { const int _e10 = n_points;
    for (ic = 1; ic <= _e10; ++ic) {
      if ((!l_within_bl(ic))) {
        ent_mass_d(ic) = fmin2(ent_mass_d(ic), max_ent(ic));
      }
    } }
  }
  }
  if (plume_model_diags.core_ent_ratio.flag) {
    throw std::runtime_error("set_ent: lines 262-265 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::cm
