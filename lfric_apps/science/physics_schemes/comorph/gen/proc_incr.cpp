// proc_incr (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/proc_incr.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/phase_change_coefs_mod.hpp"

namespace lfric::physics::cm {

// proc_incr (proc_incr.f90 lines 37-102)
void proc_incr(int n_points, int nc, int* index_ic_p, lg l_full_do, float* imp_temp_p, float* imp_q_vap_p, float* coefs_p, float* dq_proc_p) {
  using phase_change_coefs_mod::n_coefs;
  using phase_change_coefs_mod::i_q;
  using phase_change_coefs_mod::i_t;
  using phase_change_coefs_mod::i_0;
  V1<int> index_ic{index_ic_p, 1};
  V1<float> imp_temp{imp_temp_p, 1};
  V1<float> imp_q_vap{imp_q_vap_p, 1};
  V2<float> coefs{coefs_p, 1, (n_points), 1, (n_coefs)};
  V1<float> dq_proc{dq_proc_p, 1};
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  if (l_full_do) {
    { const int _e1 = n_points;
    for (ic = 1; ic <= _e1; ++ic) {
      dq_proc(ic) = (((coefs(ic, i_q) * imp_q_vap(ic)) + (coefs(ic, i_t) * imp_temp(ic))) + coefs(ic, i_0));
    } }
  } else {
    { const int _e2 = nc;
    for (ic2 = 1; ic2 <= _e2; ++ic2) {
      ic = index_ic(ic2);
      dq_proc(ic) = (((coefs(ic, i_q) * imp_q_vap(ic)) + (coefs(ic, i_t) * imp_temp(ic))) + coefs(ic, i_0));
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
