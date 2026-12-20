// fall_out (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/fall_out.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"

namespace lfric::physics::cm {

// fall_out_flux (fall_out.f90 lines 87-215)
void fall_out_flux(int n_points, int nc, int* index_ic_p, float* wf_cond_p, float* delta_t_p, float* vert_len_p, float* dt_over_rhod_lz_p, float* q_cond_p, float* flux_cond_p, lg l_diags, int i_cond, moist_proc_diags_type& moist_proc_diags, int n_points_diag, int n_diags, float* diags_super_p) {
  using comorph_constants_mod::one;
  using comorph_constants_mod::indi_thresh;
  V1<int> index_ic{index_ic_p, 1};
  V1<float> wf_cond{wf_cond_p, 1};
  V1<float> delta_t{delta_t_p, 1};
  V1<float> vert_len{vert_len_p, 1};
  V1<float> dt_over_rhod_lz{dt_over_rhod_lz_p, 1};
  V1<float> q_cond{q_cond_p, 1};
  V1<float> flux_cond{flux_cond_p, 1};
  V2<float> diags_super{diags_super_p, 1, (n_points_diag), 1, (n_diags)};
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_super = uninit_value<int>();
  if ((static_cast<float>(nc) > (indi_thresh * static_cast<float>(n_points)))) {
    { const int _e1 = n_points;
    for (ic = 1; ic <= _e1; ++ic) {
      flux_cond(ic) = (q_cond(ic) * ((one - (one / ((one + ((wf_cond(ic) * delta_t(ic)) / vert_len(ic))))))));
    } }
    { const int _e2 = n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      q_cond(ic) = (q_cond(ic) - flux_cond(ic));
    } }
    if (l_diags) {
      if (moist_proc_diags.diags_cond(i_cond).pt->dq_fall.flag) {
        throw std::runtime_error("fall_out_flux: lines 163-168 not ported (not run in the BOMEX reference)");
      }
    }
    { const int _e3 = n_points;
    for (ic = 1; ic <= _e3; ++ic) {
      flux_cond(ic) = (flux_cond(ic) / dt_over_rhod_lz(ic));
    } }
  } else {
    throw std::runtime_error("fall_out_flux: lines 182-209 not ported (not run in the BOMEX reference)");
  }
  return;
}

// fall_out (fall_out.f90 lines 32-79)
void fall_out(int n_points, float* wf_cond_p, float* dt_over_lz_p, float* q_cond_in_p, float* q_cond_out_p) {
  using comorph_constants_mod::one;
  V1<float> wf_cond{wf_cond_p, 1};
  V1<float> dt_over_lz{dt_over_lz_p, 1};
  V1<float> q_cond_in{q_cond_in_p, 1};
  V1<float> q_cond_out{q_cond_out_p, 1};
  [[maybe_unused]] int ic = uninit_value<int>();
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    q_cond_out(ic) = (q_cond_in(ic) / ((one + (wf_cond(ic) * dt_over_lz(ic)))));
  } }
  return;
}

}  // namespace lfric::physics::cm
