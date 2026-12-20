// calc_cond_temp (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_cond_temp.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/phase_change_coefs_mod.hpp"

namespace lfric::physics::cm {

// calc_cond_temp (calc_cond_temp.f90 lines 32-142)
void calc_cond_temp(int n_points, int nc, int* index_ic_p, lg l_full_do, lg l_ice, float* qsat_liq_ref_p, float* qsat_ice_ref_p, float* dqsatdt_p, float* kq_cond_p, float* imp_temp_p, float* imp_q_vap_p, float* coefs_cond_p, float* cond_temp_p) {
  using comorph_constants_mod::zero;
  using phase_change_coefs_mod::n_coefs;
  using phase_change_coefs_mod::i_q;
  using phase_change_coefs_mod::i_t;
  using phase_change_coefs_mod::i_0;
  V1<int> index_ic{index_ic_p, 1};
  V1<float> qsat_liq_ref{qsat_liq_ref_p, 1};
  V1<float> qsat_ice_ref{qsat_ice_ref_p, 1};
  V1<float> dqsatdt{dqsatdt_p, 1};
  V1<float> kq_cond{kq_cond_p, 1};
  V1<float> imp_temp{imp_temp_p, 1};
  V1<float> imp_q_vap{imp_q_vap_p, 1};
  V2<float> coefs_cond{coefs_cond_p, 1, (n_points), 1, (n_coefs)};
  V1<float> cond_temp{cond_temp_p, 1};
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  if (l_full_do) {
    { const int _e1 = n_points;
    for (ic = 1; ic <= _e1; ++ic) {
      cond_temp(ic) = (((((((kq_cond(ic) - coefs_cond(ic, i_q))) * imp_q_vap(ic)) - (coefs_cond(ic, i_t) * imp_temp(ic))) - coefs_cond(ic, i_0))) / dqsatdt(ic));
    } }
    if (l_ice) {
      { const int _e2 = n_points;
      for (ic = 1; ic <= _e2; ++ic) {
        cond_temp(ic) = (cond_temp(ic) - ((kq_cond(ic) * ((qsat_ice_ref(ic) - qsat_liq_ref(ic)))) / dqsatdt(ic)));
      } }
    }
    { const int _e3 = n_points;
    for (ic = 1; ic <= _e3; ++ic) {
      if ((kq_cond(ic) > zero)) {
        cond_temp(ic) = (cond_temp(ic) / kq_cond(ic));
      } else {
        cond_temp(ic) = zero;
      }
    } }
  } else {
    { const int _e4 = nc;
    for (ic2 = 1; ic2 <= _e4; ++ic2) {
      ic = index_ic(ic2);
      cond_temp(ic) = (((((((kq_cond(ic) - coefs_cond(ic, i_q))) * imp_q_vap(ic)) - (coefs_cond(ic, i_t) * imp_temp(ic))) - coefs_cond(ic, i_0))) / dqsatdt(ic));
    } }
    if (l_ice) {
      { const int _e5 = nc;
      for (ic2 = 1; ic2 <= _e5; ++ic2) {
        ic = index_ic(ic2);
        cond_temp(ic) = (cond_temp(ic) - ((kq_cond(ic) * ((qsat_ice_ref(ic) - qsat_liq_ref(ic)))) / dqsatdt(ic)));
      } }
    }
    { const int _e6 = nc;
    for (ic2 = 1; ic2 <= _e6; ++ic2) {
      ic = index_ic(ic2);
      cond_temp(ic) = (cond_temp(ic) / kq_cond(ic));
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
