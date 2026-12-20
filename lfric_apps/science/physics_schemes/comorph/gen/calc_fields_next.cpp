// calc_fields_next (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_fields_next.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/grid_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/lat_heat_mod.hpp"
#include "science/physics_schemes/comorph/gen/dry_adiabat.hpp"
#include "science/physics_schemes/comorph/gen/set_cp_tot.hpp"
#include "science/physics_schemes/comorph/gen/lat_heat_mod.hpp"

namespace lfric::physics::cm {

// calc_fields_next (calc_fields_next.f90 lines 29-137)
void calc_fields_next(int n_points, int n_points_super, float* grid_k_p, float* grid_next_p, float* grid_kpdk_p, float* fields_k_p, float* fields_kpdk_p, float* tl_k_p, float* qt_k_p, float* tl_next_p, float* qt_next_p, float* winds_next_p) {
  using comorph_constants_mod::one;
  using grid_type_mod::n_grid;
  using grid_type_mod::i_height;
  using grid_type_mod::i_pressure;
  using fields_type_mod::i_wind_u;
  using fields_type_mod::i_wind_w;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_q_cl;
  using fields_type_mod::i_qc_first;
  using fields_type_mod::i_qc_last;
  using lat_heat_mod::i_phase_change_evp;
  V2<float> grid_k{grid_k_p, 1, (n_points_super), 1, (n_grid)};
  V2<float> grid_next{grid_next_p, 1, (n_points_super), 1, (n_grid)};
  V2<float> grid_kpdk{grid_kpdk_p, 1, (n_points_super), 1, (n_grid)};
  V2<float> fields_k{fields_k_p, 1, (n_points_super), i_wind_u, (i_qc_last) - (i_wind_u) + 1};
  V2<float> fields_kpdk{fields_kpdk_p, 1, (n_points_super), i_wind_u, (i_qc_last) - (i_wind_u) + 1};
  V1<float> tl_k{tl_k_p, 1};
  V1<float> qt_k{qt_k_p, 1};
  V1<float> tl_next{tl_next_p, 1};
  V1<float> qt_next{qt_next_p, 1};
  V2<float> winds_next{winds_next_p, 1, (n_points), i_wind_u, (i_wind_w) - (i_wind_u) + 1};
  [[maybe_unused]] A1<float> cp_tot(1, n_points);
  [[maybe_unused]] A1<float> interp(1, n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    tl_next(ic) = fields_kpdk(ic, i_temperature);
    qt_next(ic) = (fields_kpdk(ic, i_q_vap) + fields_kpdk(ic, i_q_cl));
  } }
  dry_adiabat(n_points, n_points_super, &grid_kpdk(1, i_pressure), &grid_k(1, i_pressure), &fields_kpdk(1, i_q_vap), &fields_kpdk(1, i_qc_first), ptr(tl_next));
  set_cp_tot(n_points, n_points_super, &fields_kpdk(1, i_q_vap), &fields_kpdk(1, i_qc_first), ptr(cp_tot));
  lat_heat_incr(n_points, n_points, i_phase_change_evp, ptr(cp_tot), ptr(tl_next), nullptr, nullptr, &fields_kpdk(1, i_q_cl));
  { const int _e2 = n_points;
  for (ic = 1; ic <= _e2; ++ic) {
    interp(ic) = (((grid_next(ic, i_height) - grid_k(ic, i_height))) / ((grid_kpdk(ic, i_height) - grid_k(ic, i_height))));
  } }
  { const int _e3 = n_points;
  for (ic = 1; ic <= _e3; ++ic) {
    tl_next(ic) = ((((one - interp(ic))) * tl_k(ic)) + (interp(ic) * tl_next(ic)));
    qt_next(ic) = ((((one - interp(ic))) * qt_k(ic)) + (interp(ic) * qt_next(ic)));
  } }
  { const int _e4 = i_wind_w;
  for (i_field = i_wind_u; i_field <= _e4; ++i_field) {
    { const int _e5 = n_points;
    for (ic = 1; ic <= _e5; ++ic) {
      winds_next(ic, i_field) = ((((one - interp(ic))) * fields_k(ic, i_field)) + (interp(ic) * fields_kpdk(ic, i_field)));
    } }
  } }
  return;
}

}  // namespace lfric::physics::cm
