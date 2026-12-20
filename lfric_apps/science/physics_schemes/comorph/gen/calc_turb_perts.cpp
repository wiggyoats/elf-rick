// calc_turb_perts (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_turb_perts.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/turb_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"

namespace lfric::physics::cm {

// calc_turb_perts (calc_turb_perts.f90 lines 33-115)
void calc_turb_perts(int n_points, int n_points_super, float* turb_super_p, float* turb_pert_fields_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::sqrt_min_float;
  using comorph_constants_mod::par_gen_pert_fac;
  using comorph_constants_mod::par_gen_w_fac;
  using turb_type_mod::n_turb;
  using turb_type_mod::i_w_var;
  using turb_type_mod::i_f_templ;
  using turb_type_mod::i_f_q_tot;
  using turb_type_mod::i_f_wind_u;
  using turb_type_mod::i_f_wind_v;
  using fields_type_mod::i_wind_u;
  using fields_type_mod::i_wind_v;
  using fields_type_mod::i_wind_w;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_temperature;
  V2<float> turb_super{turb_super_p, 1, (n_points_super), 1, (n_turb)};
  V2<float> turb_pert_fields{turb_pert_fields_p, 1, (n_points), i_wind_u, (i_q_vap) - (i_wind_u) + 1};
  [[maybe_unused]] A1<float> work_w(1, n_points);
  [[maybe_unused]] A1<float> recip_w(1, n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    work_w(ic) = std::sqrt(turb_super(ic, i_w_var));
  } }
  { const int _e2 = n_points;
  for (ic = 1; ic <= _e2; ++ic) {
    if ((work_w(ic) < sqrt_min_float)) {
      work_w(ic) = zero;
      recip_w(ic) = zero;
    } else {
      recip_w(ic) = (one / work_w(ic));
    }
  } }
  { const int _e3 = n_points;
  for (ic = 1; ic <= _e3; ++ic) {
    turb_pert_fields(ic, i_wind_w) = (par_gen_w_fac * work_w(ic));
  } }
  { const int _e4 = n_points;
  for (ic = 1; ic <= _e4; ++ic) {
    recip_w(ic) = (par_gen_pert_fac * recip_w(ic));
  } }
  { const int _e5 = n_points;
  for (ic = 1; ic <= _e5; ++ic) {
    turb_pert_fields(ic, i_wind_u) = (recip_w(ic) * turb_super(ic, i_f_wind_u));
  } }
  { const int _e6 = n_points;
  for (ic = 1; ic <= _e6; ++ic) {
    turb_pert_fields(ic, i_wind_v) = (recip_w(ic) * turb_super(ic, i_f_wind_v));
  } }
  { const int _e7 = n_points;
  for (ic = 1; ic <= _e7; ++ic) {
    turb_pert_fields(ic, i_temperature) = (recip_w(ic) * turb_super(ic, i_f_templ));
  } }
  { const int _e8 = n_points;
  for (ic = 1; ic <= _e8; ++ic) {
    turb_pert_fields(ic, i_q_vap) = (recip_w(ic) * turb_super(ic, i_f_q_tot));
  } }
  return;
}

}  // namespace lfric::physics::cm
