// env_half_mod (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/env_half_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/env_half_mod.hpp"
#include "science/physics_schemes/comorph/gen/compress.hpp"

namespace lfric::physics::cm {

// env_half_interp (env_half_mod.f90 lines 43-168)
void env_half_interp(int k_full, int k_half, int n_points_super, cmpr_type& cmpr, V3<double>& height_full, float* height_k_p, float* height_half_p, V3<double>& wind_w, double* virt_temp_half_p, float* wind_w_k_p, float* env_half_p) {
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using comorph_constants_mod::one;
  using env_half_mod::n_env_half;
  using env_half_mod::i_wind_w_half;
  using env_half_mod::i_virt_temp;
  V1<float> height_k{height_k_p, 1};
  V1<float> height_half{height_half_p, 1};
  V3<double> virt_temp_half{virt_temp_half_p, 1, (nx_full), 1, (ny_full), k_bot_conv, ((k_top_conv + 1)) - (k_bot_conv) + 1};
  V1<float> wind_w_k{wind_w_k_p, 1};
  V2<float> env_half{env_half_p, 1, (n_points_super), 1, (n_env_half)};
  [[maybe_unused]] A1<float> weight(1, cmpr.n_points);
  [[maybe_unused]] A1<float> work_cmpr(1, cmpr.n_points);
  [[maybe_unused]] A1<int> lb(1, 3);
  [[maybe_unused]] A1<int> ub(1, 3);
  [[maybe_unused]] int ic = uninit_value<int>();
  if (((k_full > k_top_conv) || (k_full < k_bot_conv))) {
    { const int _e1 = cmpr.n_points;
    for (ic = 1; ic <= _e1; ++ic) {
      env_half(ic, i_wind_w_half) = wind_w_k(ic);
    } }
  } else {
    for (int _i2 = 1; _i2 <= 3; ++_i2)
      lb(_i2) = height_full.lb(_i2 - (1) + 1);
    for (int _i3 = 1; _i3 <= 3; ++_i3)
      ub(_i3) = height_full.ub(_i3 - (1) + 1);
    compress(cmpr, &lb(1), &ub(1), &height_full(height_full.lb(1), height_full.lb(2), k_full), ptr(work_cmpr));
    { const int _e4 = cmpr.n_points;
    for (ic = 1; ic <= _e4; ++ic) {
      weight(ic) = (((height_half(ic) - height_k(ic))) / ((work_cmpr(ic) - height_k(ic))));
    } }
    for (int _i5 = 1; _i5 <= 3; ++_i5)
      lb(_i5) = wind_w.lb(_i5 - (1) + 1);
    for (int _i6 = 1; _i6 <= 3; ++_i6)
      ub(_i6) = wind_w.ub(_i6 - (1) + 1);
    compress(cmpr, &lb(1), &ub(1), &wind_w(wind_w.lb(1), wind_w.lb(2), k_full), ptr(work_cmpr));
    { const int _e7 = cmpr.n_points;
    for (ic = 1; ic <= _e7; ++ic) {
      env_half(ic, i_wind_w_half) = ((((one - weight(ic))) * wind_w_k(ic)) + (weight(ic) * work_cmpr(ic)));
    } }
  }
  lb(1 + 0) = 1;
  lb(1 + 1) = 1;
  lb(1 + 2) = k_bot_conv;
  ub(1 + 0) = nx_full;
  ub(1 + 1) = ny_full;
  ub(1 + 2) = (k_top_conv + 1);
  compress(cmpr, &lb(1), &ub(1), &virt_temp_half(1, 1, k_half), &env_half(1, i_virt_temp));
  return;
}

}  // namespace lfric::physics::cm
