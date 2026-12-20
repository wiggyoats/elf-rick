// calc_env_nsq (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_env_nsq.hpp"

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
#include "science/physics_schemes/comorph/gen/dry_adiabat.hpp"

namespace lfric::physics::cm {

// calc_env_nsq (calc_env_nsq.f90 lines 29-123)
void calc_env_nsq(int n_points, int n_points_env, lg l_to_full_level, float* env_prev_virt_temp_p, float* env_next_virt_temp_p, float* grid_prev_p, float* grid_next_p, float* env_k_fields_p, float* nsq_dry_p) {
  using comorph_constants_mod::gravity;
  using grid_type_mod::n_grid;
  using grid_type_mod::i_height;
  using grid_type_mod::i_pressure;
  using fields_type_mod::n_fields;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_qc_first;
  V1<float> env_prev_virt_temp{env_prev_virt_temp_p, 1};
  V1<float> env_next_virt_temp{env_next_virt_temp_p, 1};
  V2<float> grid_prev{grid_prev_p, 1, (n_points_env), 1, (n_grid)};
  V2<float> grid_next{grid_next_p, 1, (n_points_env), 1, (n_grid)};
  V2<float> env_k_fields{env_k_fields_p, 1, (n_points_env), 1, (n_fields)};
  V1<float> nsq_dry{nsq_dry_p, 1};
  [[maybe_unused]] A1<float> virt_temp_test(1, n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    virt_temp_test(ic) = env_k_fields(ic, i_temperature);
  } }
  if (l_to_full_level) {
    dry_adiabat(n_points, n_points_env, &grid_next(1, i_pressure), &grid_prev(1, i_pressure), &env_k_fields(1, i_q_vap), &env_k_fields(1, i_qc_first), ptr(virt_temp_test));
    { const int _e2 = n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      virt_temp_test(ic) = ((virt_temp_test(ic) * env_next_virt_temp(ic)) / env_k_fields(ic, i_temperature));
      nsq_dry(ic) = ((((gravity / env_prev_virt_temp(ic))) * ((virt_temp_test(ic) - env_prev_virt_temp(ic)))) / ((grid_next(ic, i_height) - grid_prev(ic, i_height))));
    } }
  } else {
    dry_adiabat(n_points, n_points_env, &grid_prev(1, i_pressure), &grid_next(1, i_pressure), &env_k_fields(1, i_q_vap), &env_k_fields(1, i_qc_first), ptr(virt_temp_test));
    { const int _e3 = n_points;
    for (ic = 1; ic <= _e3; ++ic) {
      virt_temp_test(ic) = ((virt_temp_test(ic) * env_prev_virt_temp(ic)) / env_k_fields(ic, i_temperature));
      nsq_dry(ic) = ((((gravity / env_next_virt_temp(ic))) * ((env_next_virt_temp(ic) - virt_temp_test(ic)))) / ((grid_next(ic, i_height) - grid_prev(ic, i_height))));
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
