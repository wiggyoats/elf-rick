// calc_core_mean_ratio (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_core_mean_ratio.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/parcel_type_mod.hpp"

namespace lfric::physics::cm {

// calc_core_mean_ratio (calc_core_mean_ratio.f90 lines 29-106)
void calc_core_mean_ratio(int n_points, int n_points_super, lg l_down, float* par_mean_virt_temp_p, float* par_core_virt_temp_p, float* par_conv_super_p, float* core_mean_ratio_p) {
  using comorph_constants_mod::min_cmr;
  using comorph_constants_mod::max_cmr;
  using comorph_constants_mod::zero;
  using parcel_type_mod::n_par;
  using parcel_type_mod::i_edge_virt_temp;
  V1<float> par_mean_virt_temp{par_mean_virt_temp_p, 1};
  V1<float> par_core_virt_temp{par_core_virt_temp_p, 1};
  V2<float> par_conv_super{par_conv_super_p, 1, (n_points_super), 1, (n_par)};
  V1<float> core_mean_ratio{core_mean_ratio_p, 1};
  [[maybe_unused]] float mean_buoy = uninit_value<float>();
  [[maybe_unused]] float core_buoy = uninit_value<float>();
  [[maybe_unused]] int ic = uninit_value<int>();
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    core_mean_ratio(ic) = max_cmr;
  } }
  if (l_down) {
    { const int _e2 = n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      mean_buoy = (par_mean_virt_temp(ic) - par_conv_super(ic, i_edge_virt_temp));
      core_buoy = (par_core_virt_temp(ic) - par_conv_super(ic, i_edge_virt_temp));
      if (((mean_buoy < zero) && (core_buoy < zero))) {
        core_mean_ratio(ic) = (core_buoy / mean_buoy);
      }
    } }
  } else {
    { const int _e3 = n_points;
    for (ic = 1; ic <= _e3; ++ic) {
      mean_buoy = (par_mean_virt_temp(ic) - par_conv_super(ic, i_edge_virt_temp));
      core_buoy = (par_core_virt_temp(ic) - par_conv_super(ic, i_edge_virt_temp));
      if (((mean_buoy > zero) && (core_buoy > zero))) {
        core_mean_ratio(ic) = (core_buoy / mean_buoy);
      }
    } }
  }
  { const int _e4 = n_points;
  for (ic = 1; ic <= _e4; ++ic) {
    core_mean_ratio(ic) = fmax2(fmin2(core_mean_ratio(ic), max_cmr), min_cmr);
  } }
  return;
}

}  // namespace lfric::physics::cm
