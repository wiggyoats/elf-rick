// calc_mean_q_cl_with_core (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_mean_q_cl_with_core.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/lat_heat_mod.hpp"
#include "science/physics_schemes/comorph/gen/set_cp_tot.hpp"
#include "science/physics_schemes/comorph/gen/lat_heat_mod.hpp"
#include "science/physics_schemes/comorph/gen/set_par_cloudfrac.hpp"

namespace lfric::physics::cm {

// calc_mean_q_cl_with_core (calc_mean_q_cl_with_core.f90 lines 35-149)
void calc_mean_q_cl_with_core(int n_points, int n_points_super, int n_fields_tot, float* core_q_cl_p, float* core_mean_ratio_p, float* par_mean_fields_p) {
  using comorph_constants_mod::one;
  using comorph_constants_mod::sqrt_min_delta;
  using comorph_constants_mod::l_cv_cloudfrac;
  using comorph_constants_mod::i_mean_q_cl;
  using comorph_constants_mod::i_mean_q_cl_full;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_q_cl;
  using fields_type_mod::i_qc_first;
  using fields_type_mod::i_cf_liq;
  using lat_heat_mod::i_phase_change_con;
  V1<float> core_q_cl{core_q_cl_p, 1};
  V1<float> core_mean_ratio{core_mean_ratio_p, 1};
  V2<float> par_mean_fields{par_mean_fields_p, 1, (n_points_super), 1, (n_fields_tot)};
  const float almost_one = (one - sqrt_min_delta);
  [[maybe_unused]] A1<float> dq_cond(1, n_points);
  [[maybe_unused]] A1<float> cp_tot(1, n_points);
  [[maybe_unused]] int nc = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic(1, n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  nc = 0;
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    if ((core_q_cl(ic) > (par_mean_fields(ic, i_q_cl) * core_mean_ratio(ic)))) {
      nc = (nc + 1);
      index_ic(nc) = ic;
    }
  } }
  if ((nc > 0)) {
    if ((i_mean_q_cl == i_mean_q_cl_full)) {
      { const int _e2 = nc;
      for (ic2 = 1; ic2 <= _e2; ++ic2) {
        ic = index_ic(ic2);
        dq_cond(ic) = ((core_q_cl(ic) / core_mean_ratio(ic)) - par_mean_fields(ic, i_q_cl));
        dq_cond(ic) = fmin2(dq_cond(ic), (almost_one * par_mean_fields(ic, i_q_vap)));
      } }
    }
    set_cp_tot(n_points, n_points_super, &par_mean_fields(1, i_q_vap), &par_mean_fields(1, i_qc_first), ptr(cp_tot));
    lat_heat_incr(n_points, nc, i_phase_change_con, ptr(cp_tot), &par_mean_fields(1, i_temperature), ptr(index_ic), nullptr, ptr(dq_cond));
    { const int _e3 = nc;
    for (ic2 = 1; ic2 <= _e3; ++ic2) {
      ic = index_ic(ic2);
      par_mean_fields(ic, i_q_cl) = (par_mean_fields(ic, i_q_cl) + dq_cond(ic));
      par_mean_fields(ic, i_q_vap) = (par_mean_fields(ic, i_q_vap) - dq_cond(ic));
    } }
    if (l_cv_cloudfrac) {
      set_par_cloudfrac(n_points, n_points_super, n_points_super, &par_mean_fields(1, i_qc_first), &par_mean_fields(1, i_cf_liq));
    }
  }
  return;
}

}  // namespace lfric::physics::cm
