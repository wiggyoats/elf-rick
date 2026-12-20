// calc_kqkt (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_kqkt.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"

namespace lfric::physics::cm {

// calc_kqkt (calc_kqkt.f90 lines 31-96)
void calc_kqkt(int n_points, float area_coef, float* n_cond_p, float* r_cond_p, float* wf_cond_p, float* rho_dry_p, float* kq_cond_p, float* kt_cond_p) {
  using comorph_constants_mod::pi;
  using comorph_constants_mod::mol_diff_q;
  using comorph_constants_mod::mol_diff_t;
  using comorph_constants_mod::vent_factor;
  using comorph_constants_mod::four;
  V1<float> n_cond{n_cond_p, 1};
  V1<float> r_cond{r_cond_p, 1};
  V1<float> wf_cond{wf_cond_p, 1};
  V1<float> rho_dry{rho_dry_p, 1};
  V1<float> kq_cond{kq_cond_p, 1};
  V1<float> kt_cond{kt_cond_p, 1};
  [[maybe_unused]] A1<float> work(1, n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    work(ic) = ((vent_factor * r_cond(ic)) * wf_cond(ic));
  } }
  { const int _e2 = n_points;
  for (ic = 1; ic <= _e2; ++ic) {
    kq_cond(ic) = ((four * mol_diff_q) + work(ic));
    kt_cond(ic) = ((four * mol_diff_t) + work(ic));
  } }
  { const int _e3 = n_points;
  for (ic = 1; ic <= _e3; ++ic) {
    work(ic) = ((((area_coef * n_cond(ic)) * rho_dry(ic)) * pi) * r_cond(ic));
  } }
  { const int _e4 = n_points;
  for (ic = 1; ic <= _e4; ++ic) {
    kq_cond(ic) = (kq_cond(ic) * work(ic));
    kt_cond(ic) = (kt_cond(ic) * work(ic));
  } }
  return;
}

}  // namespace lfric::physics::cm
