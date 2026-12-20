// ice_rain_to_graupel (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/ice_rain_to_graupel.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"

namespace lfric::physics::cm {

// ice_rain_to_graupel (ice_rain_to_graupel.f90 lines 34-198)
void ice_rain_to_graupel(int n_points, int nc_col_cf, int* index_ic_col_cf_p, int& nc_graup, int* index_ic_graup_p, float* dq_col_cf_p, float* dq_col_rain_tot_p, float* q_rain_p, float* kq_rain_p, float* kt_rain_p, float* n_cf_p, float* n_rain_p, float* q_loc_cf_p, float* q_loc_rain_p, float* q_cf_p, float* q_graup_p, float* dq_frz_cf_p, float* dq_frz_graup_p, float* kq_graup_p, float* kt_graup_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::min_float;
  V1<int> index_ic_col_cf{index_ic_col_cf_p, 1};
  V1<int> index_ic_graup{index_ic_graup_p, 1};
  V1<float> dq_col_cf{dq_col_cf_p, 1};
  V1<float> dq_col_rain_tot{dq_col_rain_tot_p, 1};
  V1<float> q_rain{q_rain_p, 1};
  V1<float> kq_rain{kq_rain_p, 1};
  V1<float> kt_rain{kt_rain_p, 1};
  V1<float> n_cf{n_cf_p, 1};
  V1<float> n_rain{n_rain_p, 1};
  V1<float> q_loc_cf{q_loc_cf_p, 1};
  V1<float> q_loc_rain{q_loc_rain_p, 1};
  V1<float> q_cf{q_cf_p, 1};
  V1<float> q_graup{q_graup_p, 1};
  V1<float> dq_frz_cf{dq_frz_cf_p, 1};
  V1<float> dq_frz_graup{dq_frz_graup_p, 1};
  V1<float> kq_graup{kq_graup_p, 1};
  V1<float> kt_graup{kt_graup_p, 1};
  [[maybe_unused]] A1<float> dq_col_cf_cmpr(1, nc_col_cf);
  [[maybe_unused]] lg l_added_where_none = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] float frac_rain = uninit_value<float>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  l_added_where_none = false;
  { const int _e1 = nc_col_cf;
  for (ic2 = 1; ic2 <= _e1; ++ic2) {
    ic = index_ic_col_cf(ic2);
    if ((!(q_graup(ic) > zero))) {
      l_added_where_none = true;
      goto over_nc_col_cf_exit;
    }
  } }
  over_nc_col_cf_exit:;
  { const int _e2 = nc_col_cf;
  for (ic2 = 1; ic2 <= _e2; ++ic2) {
    ic = index_ic_col_cf(ic2);
    q_cf(ic) = (q_cf(ic) - dq_col_cf(ic));
    q_graup(ic) = (q_graup(ic) + dq_col_cf(ic));
    dq_frz_cf(ic) = (dq_frz_cf(ic) - dq_col_cf(ic));
    dq_frz_graup(ic) = (dq_frz_graup(ic) + dq_col_cf(ic));
  } }
  if (l_added_where_none) {
    nc_graup = 0;
    { const int _e3 = n_points;
    for (ic = 1; ic <= _e3; ++ic) {
      if ((q_graup(ic) > zero)) {
        nc_graup = (nc_graup + 1);
        index_ic_graup(nc_graup) = ic;
      }
    } }
  }
  { const int _e4 = nc_col_cf;
  for (ic2 = 1; ic2 <= _e4; ++ic2) {
    ic = index_ic_col_cf(ic2);
    frac_rain = (dq_col_cf(ic) / fmax2((q_rain(ic) + dq_col_rain_tot(ic)), min_float));
    kt_graup(ic) = fmax2(kt_graup(ic), (kt_rain(ic) * frac_rain));
    kq_graup(ic) = fmax2(kq_graup(ic), (kq_rain(ic) * frac_rain));
  } }
  { const int _e5 = nc_col_cf;
  for (ic2 = 1; ic2 <= _e5; ++ic2) {
    ic = index_ic_col_cf(ic2);
    dq_col_cf_cmpr(ic2) = ((dq_col_cf(ic) * ((n_rain(ic) * q_loc_cf(ic)))) / ((n_cf(ic) * q_loc_rain(ic))));
  } }
  { const int _e6 = nc_col_cf;
  for (ic2 = 1; ic2 <= _e6; ++ic2) {
    ic = index_ic_col_cf(ic2);
    dq_col_cf_cmpr(ic2) = fmin2(dq_col_cf_cmpr(ic2), q_cf(ic));
  } }
  { const int _e7 = nc_col_cf;
  for (ic2 = 1; ic2 <= _e7; ++ic2) {
    ic = index_ic_col_cf(ic2);
    q_cf(ic) = (q_cf(ic) - dq_col_cf_cmpr(ic2));
    q_graup(ic) = (q_graup(ic) + dq_col_cf_cmpr(ic2));
  } }
  return;
}

}  // namespace lfric::physics::cm
