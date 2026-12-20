// modify_coefs_ice (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/modify_coefs_ice.hpp"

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

// modify_coefs_ice (modify_coefs_ice.f90 lines 34-193)
void modify_coefs_ice(int n_points, int nc_cor, int* index_ic_cor_p, float* l_sub_p, float* l_fus_p, float* cp_tot_p, float* q_cond_p, float* dq_cond_p, float* dq_melt_p, lg* l_melt_p, float* coefs_cond_p, float* coefs_melt_p, float* coefs_cond_m_p, float* coefs_temp_p, float* coefs_q_vap_p) {
  using comorph_constants_mod::zero;
  using phase_change_coefs_mod::n_coefs;
  using phase_change_coefs_mod::i_q;
  using phase_change_coefs_mod::i_t;
  using phase_change_coefs_mod::i_0;
  V1<int> index_ic_cor{index_ic_cor_p, 1};
  V1<float> l_sub{l_sub_p, 1};
  V1<float> l_fus{l_fus_p, 1};
  V1<float> cp_tot{cp_tot_p, 1};
  V1<float> q_cond{q_cond_p, 1};
  V1<float> dq_cond{dq_cond_p, 1};
  V1<float> dq_melt{dq_melt_p, 1};
  V1<lg> l_melt{l_melt_p, 1};
  V2<float> coefs_cond{coefs_cond_p, 1, (n_points), 1, (n_coefs)};
  V2<float> coefs_melt{coefs_melt_p, 1, (n_points), 1, (n_coefs)};
  V2<float> coefs_cond_m{coefs_cond_m_p, 1, (n_points), 1, (n_coefs)};
  V2<float> coefs_temp{coefs_temp_p, 1, (n_points), 1, (n_coefs)};
  V2<float> coefs_q_vap{coefs_q_vap_p, 1, (n_points), 1, (n_coefs)};
  [[maybe_unused]] int nc_melt = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic_melt(1, nc_cor);
  [[maybe_unused]] float lrcp = uninit_value<float>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  nc_melt = 0;
  { const int _e1 = nc_cor;
  for (ic2 = 1; ic2 <= _e1; ++ic2) {
    ic = index_ic_cor(ic2);
    if (l_melt(ic)) {
      nc_melt = (nc_melt + 1);
      index_ic_melt(nc_melt) = ic;
    }
  } }
  { const int _e2 = nc_cor;
  for (ic2 = 1; ic2 <= _e2; ++ic2) {
    ic = index_ic_cor(ic2);
    coefs_q_vap(ic, i_q) = (coefs_q_vap(ic, i_q) - coefs_cond(ic, i_q));
    coefs_q_vap(ic, i_t) = (coefs_q_vap(ic, i_t) - coefs_cond(ic, i_t));
    coefs_q_vap(ic, i_0) = (coefs_q_vap(ic, i_0) - coefs_cond(ic, i_0));
    lrcp = (l_sub(ic) / cp_tot(ic));
    coefs_temp(ic, i_q) = (coefs_temp(ic, i_q) - (coefs_cond(ic, i_q) * lrcp));
    coefs_temp(ic, i_t) = (coefs_temp(ic, i_t) - (coefs_cond(ic, i_t) * lrcp));
    coefs_temp(ic, i_0) = (coefs_temp(ic, i_0) - (coefs_cond(ic, i_0) * lrcp));
  } }
  if ((nc_melt > 0)) {
    { const int _e3 = nc_melt;
    for (ic2 = 1; ic2 <= _e3; ++ic2) {
      ic = index_ic_melt(ic2);
      lrcp = (l_fus(ic) / cp_tot(ic));
      coefs_temp(ic, i_q) = (coefs_temp(ic, i_q) + (coefs_melt(ic, i_q) * lrcp));
      coefs_temp(ic, i_t) = (coefs_temp(ic, i_t) + (coefs_melt(ic, i_t) * lrcp));
      coefs_temp(ic, i_0) = (coefs_temp(ic, i_0) + (coefs_melt(ic, i_0) * lrcp));
    } }
  }
  { const int _e4 = nc_cor;
  for (ic2 = 1; ic2 <= _e4; ++ic2) {
    ic = index_ic_cor(ic2);
    coefs_cond(ic, i_q) = zero;
    coefs_cond(ic, i_t) = zero;
    coefs_cond(ic, i_0) = zero;
    coefs_melt(ic, i_q) = zero;
    coefs_melt(ic, i_t) = zero;
    coefs_melt(ic, i_0) = zero;
    coefs_cond_m(ic, i_q) = zero;
    coefs_cond_m(ic, i_t) = zero;
    coefs_cond_m(ic, i_0) = zero;
  } }
  if ((nc_melt > 0)) {
    { const int _e5 = nc_melt;
    for (ic2 = 1; ic2 <= _e5; ++ic2) {
      ic = index_ic_melt(ic2);
      coefs_melt(ic, i_0) = (dq_melt(ic) * ((q_cond(ic) / ((dq_melt(ic) - dq_cond(ic))))));
      lrcp = (l_fus(ic) / cp_tot(ic));
      coefs_temp(ic, i_0) = (coefs_temp(ic, i_0) - (coefs_melt(ic, i_0) * lrcp));
    } }
  }
  { const int _e6 = nc_cor;
  for (ic2 = 1; ic2 <= _e6; ++ic2) {
    ic = index_ic_cor(ic2);
    coefs_cond(ic, i_0) = (-((q_cond(ic) - coefs_melt(ic, i_0))));
    coefs_cond_m(ic, i_0) = coefs_cond(ic, i_0);
    coefs_q_vap(ic, i_0) = (coefs_q_vap(ic, i_0) + coefs_cond(ic, i_0));
    lrcp = (l_sub(ic) / cp_tot(ic));
    coefs_temp(ic, i_0) = (coefs_temp(ic, i_0) + (coefs_cond(ic, i_0) * lrcp));
  } }
  return;
}

}  // namespace lfric::physics::cm
