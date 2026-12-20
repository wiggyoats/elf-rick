// update_edge_virt_temp (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/update_edge_virt_temp.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/sublevs_mod.hpp"
#include "science/physics_schemes/comorph/modules/parcel_type_mod.hpp"

namespace lfric::physics::cm {

// update_edge_virt_temp (update_edge_virt_temp.f90 lines 35-119)
void update_edge_virt_temp(int n_points, int max_points, lg l_down, float* core_mean_ratio_p, float* sublevs_p, int* i_next_p, float* par_conv_super_p) {
  using comorph_constants_mod::one;
  using sublevs_mod::max_sublevs;
  using sublevs_mod::n_sublev_vars;
  using sublevs_mod::j_delta_tv;
  using sublevs_mod::j_env_tv;
  using sublevs_mod::j_mean_buoy;
  using sublevs_mod::j_core_buoy;
  using parcel_type_mod::n_par;
  using parcel_type_mod::i_edge_virt_temp;
  V1<float> core_mean_ratio{core_mean_ratio_p, 1};
  V3<float> sublevs{sublevs_p, 1, (n_points), 1, (n_sublev_vars), 1, (max_sublevs)};
  V1<int> i_next{i_next_p, 1};
  V2<float> par_conv_super{par_conv_super_p, 1, (max_points), 1, (n_par)};
  [[maybe_unused]] A1<float> env_next_virt_temp(1, n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    env_next_virt_temp(ic) = (sublevs(ic, j_env_tv, i_next(ic)) + sublevs(ic, j_delta_tv, i_next(ic)));
    par_conv_super(ic, i_edge_virt_temp) = (((sublevs(ic, j_mean_buoy, i_next(ic)) + env_next_virt_temp(ic))) - (((sublevs(ic, j_core_buoy, i_next(ic)) - sublevs(ic, j_mean_buoy, i_next(ic)))) / ((core_mean_ratio(ic) - one))));
  } }
  if (l_down) {
    { const int _e2 = n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      par_conv_super(ic, i_edge_virt_temp) = fmax2(par_conv_super(ic, i_edge_virt_temp), env_next_virt_temp(ic));
    } }
  } else {
    { const int _e3 = n_points;
    for (ic = 1; ic <= _e3; ++ic) {
      par_conv_super(ic, i_edge_virt_temp) = fmin2(par_conv_super(ic, i_edge_virt_temp), env_next_virt_temp(ic));
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
