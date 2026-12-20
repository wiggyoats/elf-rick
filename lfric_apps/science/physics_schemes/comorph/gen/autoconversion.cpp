// autoconversion (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/autoconversion.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"

namespace lfric::physics::cm {

// autoconversion (autoconversion.f90 lines 29-276)
void autoconversion(int n_points, int nc, int* index_ic_p, float* delta_t_p, float* vert_len_p, float* wf_cond1_p, float* q_cond1_p, float* q_cond2_p, lg l_diags, diags_cond_type& diags_cond1, diags_cond_type& diags_cond2, int n_points_diag, int n_diags, float* diags_super_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::two;
  using comorph_constants_mod::four;
  using comorph_constants_mod::indi_thresh;
  using comorph_constants_mod::autoc_opt;
  using comorph_constants_mod::autoc_linear;
  using comorph_constants_mod::autoc_quadratic;
  using comorph_constants_mod::coef_auto;
  V1<int> index_ic{index_ic_p, 1};
  V1<float> delta_t{delta_t_p, 1};
  V1<float> vert_len{vert_len_p, 1};
  V1<float> wf_cond1{wf_cond1_p, 1};
  V1<float> q_cond1{q_cond1_p, 1};
  V1<float> q_cond2{q_cond2_p, 1};
  V2<float> diags_super{diags_super_p, 1, (n_points_diag), 1, (n_diags)};
  [[maybe_unused]] A1<float> dq_auto(1, n_points);
  [[maybe_unused]] float wf_over_lz = uninit_value<float>();
  [[maybe_unused]] float a_quad = uninit_value<float>();
  [[maybe_unused]] float b_quad = uninit_value<float>();
  [[maybe_unused]] float c_quad = uninit_value<float>();
  [[maybe_unused]] float q_cl_out = uninit_value<float>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_super = uninit_value<int>();
  if ((static_cast<float>(nc) > (indi_thresh * static_cast<float>(n_points)))) {
    if ((autoc_opt == autoc_linear)) {
      throw std::runtime_error("autoconversion: lines 135-143 not ported (not run in the BOMEX reference)");
    } else if ((autoc_opt == autoc_quadratic)) {
      { const int _e1 = n_points;
      for (ic = 1; ic <= _e1; ++ic) {
        a_quad = (delta_t(ic) * coef_auto);
        b_quad = (one + ((delta_t(ic) * wf_cond1(ic)) / vert_len(ic)));
        c_quad = (-q_cond1(ic));
        q_cl_out = fmax2(zero, ((((-b_quad) + std::sqrt(((b_quad * b_quad) - ((four * a_quad) * c_quad))))) / ((two * a_quad))));
        dq_auto(ic) = (((delta_t(ic) * coef_auto) * q_cl_out) * q_cl_out);
      } }
    }
    { const int _e2 = n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      dq_auto(ic) = fmin2(dq_auto(ic), q_cond1(ic));
      q_cond1(ic) = (q_cond1(ic) - dq_auto(ic));
      q_cond2(ic) = (q_cond2(ic) + dq_auto(ic));
    } }
    if (l_diags) {
      if (diags_cond1.dq_aut.flag) {
        throw std::runtime_error("autoconversion: lines 200-204 not ported (not run in the BOMEX reference)");
      }
      if (diags_cond2.dq_aut.flag) {
        throw std::runtime_error("autoconversion: lines 208-212 not ported (not run in the BOMEX reference)");
      }
    }
  } else {
    throw std::runtime_error("autoconversion: lines 220-270 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::cm
