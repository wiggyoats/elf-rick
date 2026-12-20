// wind_w_eqn (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/wind_w_eqn.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"

namespace lfric::physics::cm {

// wind_w_eqn (wind_w_eqn.f90 lines 28-175)
void wind_w_eqn(int n_points, float* height_prev_p, float* height_1_p, float* height_2_p, float* tv_ex_1_p, float* tv_ex_2_p, float* delta_tv_1_p, float* delta_tv_2_p, float* env_tv_1_p, float* env_tv_2_p, float* par_w_drag_p, float* buoydz_p, float* wind_w_ex_p) {
  using comorph_constants_mod::sqrt_min_float;
  using comorph_constants_mod::half;
  using comorph_constants_mod::two;
  using comorph_constants_mod::gravity;
  V1<float> height_prev{height_prev_p, 1};
  V1<float> height_1{height_1_p, 1};
  V1<float> height_2{height_2_p, 1};
  V1<float> tv_ex_1{tv_ex_1_p, 1};
  V1<float> tv_ex_2{tv_ex_2_p, 1};
  V1<float> delta_tv_1{delta_tv_1_p, 1};
  V1<float> delta_tv_2{delta_tv_2_p, 1};
  V1<float> env_tv_1{env_tv_1_p, 1};
  V1<float> env_tv_2{env_tv_2_p, 1};
  V1<float> par_w_drag{par_w_drag_p, 1};
  V1<float> buoydz{buoydz_p, 1};
  V1<float> wind_w_ex{wind_w_ex_p, 1};
  [[maybe_unused]] float buoy_1 = uninit_value<float>();
  [[maybe_unused]] float buoy_2 = uninit_value<float>();
  [[maybe_unused]] float drag_inc = uninit_value<float>();
  [[maybe_unused]] float wex = uninit_value<float>();
  [[maybe_unused]] float vert_ke = uninit_value<float>();
  [[maybe_unused]] float wt = uninit_value<float>();
  [[maybe_unused]] int ic = uninit_value<int>();
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    buoy_1 = ((gravity * ((tv_ex_1(ic) - delta_tv_1(ic)))) / fmax2(env_tv_1(ic), sqrt_min_float));
    buoy_2 = ((gravity * ((tv_ex_2(ic) - delta_tv_2(ic)))) / fmax2(env_tv_2(ic), sqrt_min_float));
    buoydz(ic) = (buoydz(ic) + ((half * ((buoy_1 + buoy_2))) * std::abs((height_2(ic) - height_1(ic)))));
    drag_inc = (-(par_w_drag(ic) * ((height_2(ic) - height_prev(ic)))));
    wex = (wind_w_ex(ic) + (half * drag_inc));
    vert_ke = (((half * wex) * std::abs(wex)) + buoydz(ic));
    wex = (fsign(std::sqrt(std::abs((two * vert_ke))), vert_ke) + (half * drag_inc));
    wt = (buoydz(ic) / fsign(fmax2(std::abs(drag_inc), sqrt_min_float), (-drag_inc)));
    if ((wind_w_ex(ic) > wt)) {
      wex = fmax2(wex, wt);
    } else {
      wex = fmin2(wex, wt);
    }
    wind_w_ex(ic) = wex;
  } }
  return;
}

}  // namespace lfric::physics::cm
