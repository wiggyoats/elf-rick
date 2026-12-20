// moist_proc_conservation (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/moist_proc_conservation.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/moist_proc_conservation_mod.hpp"

namespace lfric::physics::cm {

// moist_proc_conservation (moist_proc_conservation.f90 lines 50-300)
void moist_proc_conservation(cmpr_type& cmpr, int k, std::string call_string, int n_points_super, float* dt_over_rhod_lz_p, float* q_cond_p, float* q_vap_p, float* temperature_p, float* wind_u_p, float* wind_v_p, float* wind_w_p, float* flux_cond_p, float* fall_temp_p, float* fall_wind_u_p, float* fall_wind_v_p, float* fall_wind_w_p, A2<float>& cons_vars) {
  using comorph_constants_mod::n_cond_species;
  using moist_proc_conservation_mod::n_cons_vars;
  V1<float> dt_over_rhod_lz{dt_over_rhod_lz_p, 1};
  V2<float> q_cond{q_cond_p, 1, (n_points_super), 1, (n_cond_species)};
  V1<float> q_vap{q_vap_p, 1};
  V1<float> temperature{temperature_p, 1};
  V1<float> wind_u{wind_u_p, 1};
  V1<float> wind_v{wind_v_p, 1};
  V1<float> wind_w{wind_w_p, 1};
  V2<float> flux_cond{flux_cond_p, 1, (cmpr.n_points), 1, (n_cond_species)};
  V1<float> fall_temp{fall_temp_p, 1};
  V1<float> fall_wind_u{fall_wind_u_p, 1};
  V1<float> fall_wind_v{fall_wind_v_p, 1};
  V1<float> fall_wind_w{fall_wind_w_p, 1};
  const float tolerance = 10.0f;
  [[maybe_unused]] A2<float> cons_vars_new(1, cmpr.n_points, 1, n_cons_vars);
  [[maybe_unused]] A1<float> dq_cond_fall(1, cmpr.n_points);
  [[maybe_unused]] A1<float> max_error(1, cmpr.n_points);
  [[maybe_unused]] A1<float> cons_error(1, cmpr.n_points);
  [[maybe_unused]] A1<lg> l_bad(1, cmpr.n_points);
  [[maybe_unused]] float cp_cond = uninit_value<float>();
  [[maybe_unused]] float l_0 = uninit_value<float>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_cond = uninit_value<int>();
  [[maybe_unused]] int i_cv = uninit_value<int>();
  throw std::runtime_error("moist_proc_conservation: lines 145-299 not ported (not run in the BOMEX reference)");
}

}  // namespace lfric::physics::cm
