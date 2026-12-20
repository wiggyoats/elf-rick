// toggle_melt (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/toggle_melt.hpp"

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

// toggle_melt (toggle_melt.f90 lines 29-228)
void toggle_melt(int n_points, int nc, int* index_ic_p, lg l_switch_on, float* l_sub_p, float* l_fus_p, float* cp_tot_p, float* coefs_melt_p, float* coefs_cond_p, float* coefs_cond_m_p, float* coefs_temp_p, float* coefs_q_vap_p, lg* l_melt_p, float* coefs_cond_mlt_p, int i_ice, lg* l_trunc_mlt_p) {
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::n_cond_species_liq;
  using phase_change_coefs_mod::n_coefs;
  using phase_change_coefs_mod::i_q;
  using phase_change_coefs_mod::i_t;
  using phase_change_coefs_mod::i_0;
  V1<int> index_ic{index_ic_p, 1};
  V1<float> l_sub{l_sub_p, 1};
  V1<float> l_fus{l_fus_p, 1};
  V1<float> cp_tot{cp_tot_p, 1};
  V2<float> coefs_melt{coefs_melt_p, 1, (n_points), 1, (n_coefs)};
  V2<float> coefs_cond{coefs_cond_p, 1, (n_points), 1, (n_coefs)};
  V2<float> coefs_cond_m{coefs_cond_m_p, 1, (n_points), 1, (n_coefs)};
  V2<float> coefs_temp{coefs_temp_p, 1, (n_points), 1, (n_coefs)};
  V2<float> coefs_q_vap{coefs_q_vap_p, 1, (n_points), 1, (n_coefs)};
  V1<lg> l_melt{l_melt_p, 1};
  V2<float> coefs_cond_mlt{coefs_cond_mlt_p, 1, (n_points), 1, (n_coefs)};
  V2<lg> l_trunc_mlt{l_trunc_mlt_p, 1, (n_points), (n_cond_species_liq + 1), (n_cond_species) - ((n_cond_species_liq + 1)) + 1};
  [[maybe_unused]] float lrcp = uninit_value<float>();
  [[maybe_unused]] A1<float> coefs(1, n_coefs);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  if (l_switch_on) {
    { const int _e1 = nc;
    for (ic2 = 1; ic2 <= _e1; ++ic2) {
      ic = index_ic(ic2);
      lrcp = (l_fus(ic) / cp_tot(ic));
      coefs_temp(ic, i_q) = (coefs_temp(ic, i_q) - (coefs_melt(ic, i_q) * lrcp));
      coefs_temp(ic, i_t) = (coefs_temp(ic, i_t) - (coefs_melt(ic, i_t) * lrcp));
      coefs_temp(ic, i_0) = (coefs_temp(ic, i_0) - (coefs_melt(ic, i_0) * lrcp));
    } }
  } else {
    // switching melting off: take the melting's contribution back off the T,q solve's coefficients
    { const int _e1 = nc;
    for (ic2 = 1; ic2 <= _e1; ++ic2) {
      ic = index_ic(ic2);
      lrcp = (l_fus(ic) / cp_tot(ic));
      coefs_temp(ic, i_q) = (coefs_temp(ic, i_q) + (coefs_melt(ic, i_q) * lrcp));
      coefs_temp(ic, i_t) = (coefs_temp(ic, i_t) + (coefs_melt(ic, i_t) * lrcp));
      coefs_temp(ic, i_0) = (coefs_temp(ic, i_0) + (coefs_melt(ic, i_0) * lrcp));
    } }
  }
  { const int _e2 = nc;
  for (ic2 = 1; ic2 <= _e2; ++ic2) {
    ic = index_ic(ic2);
    coefs_q_vap(ic, i_q) = (coefs_q_vap(ic, i_q) - coefs_cond(ic, i_q));
    coefs_q_vap(ic, i_t) = (coefs_q_vap(ic, i_t) - coefs_cond(ic, i_t));
    coefs_q_vap(ic, i_0) = (coefs_q_vap(ic, i_0) - coefs_cond(ic, i_0));
    lrcp = (l_sub(ic) / cp_tot(ic));
    coefs_temp(ic, i_q) = (coefs_temp(ic, i_q) - (coefs_cond(ic, i_q) * lrcp));
    coefs_temp(ic, i_t) = (coefs_temp(ic, i_t) - (coefs_cond(ic, i_t) * lrcp));
    coefs_temp(ic, i_0) = (coefs_temp(ic, i_0) - (coefs_cond(ic, i_0) * lrcp));
  } }
  { const int _e3 = nc;
  for (ic2 = 1; ic2 <= _e3; ++ic2) {
    ic = index_ic(ic2);
    coefs(i_q) = coefs_cond(ic, i_q);
    coefs(i_t) = coefs_cond(ic, i_t);
    coefs(i_0) = coefs_cond(ic, i_0);
    coefs_cond(ic, i_q) = coefs_cond_m(ic, i_q);
    coefs_cond(ic, i_t) = coefs_cond_m(ic, i_t);
    coefs_cond(ic, i_0) = coefs_cond_m(ic, i_0);
    coefs_cond_m(ic, i_q) = coefs(i_q);
    coefs_cond_m(ic, i_t) = coefs(i_t);
    coefs_cond_m(ic, i_0) = coefs(i_0);
  } }
  { const int _e4 = nc;
  for (ic2 = 1; ic2 <= _e4; ++ic2) {
    ic = index_ic(ic2);
    coefs_q_vap(ic, i_q) = (coefs_q_vap(ic, i_q) + coefs_cond(ic, i_q));
    coefs_q_vap(ic, i_t) = (coefs_q_vap(ic, i_t) + coefs_cond(ic, i_t));
    coefs_q_vap(ic, i_0) = (coefs_q_vap(ic, i_0) + coefs_cond(ic, i_0));
    lrcp = (l_sub(ic) / cp_tot(ic));
    coefs_temp(ic, i_q) = (coefs_temp(ic, i_q) + (coefs_cond(ic, i_q) * lrcp));
    coefs_temp(ic, i_t) = (coefs_temp(ic, i_t) + (coefs_cond(ic, i_t) * lrcp));
    coefs_temp(ic, i_0) = (coefs_temp(ic, i_0) + (coefs_cond(ic, i_0) * lrcp));
  } }
  { const int _e5 = nc;
  for (ic2 = 1; ic2 <= _e5; ++ic2) {
    ic = index_ic(ic2);
    l_melt(ic) = l_switch_on;
  } }
  if (((l_trunc_mlt_p != nullptr) && ((!l_switch_on)))) {
    // the receiving liquid species' rates were truncated: undo modify_coefs_liq's subtraction of the melting
    { const int _e6 = nc;
    for (ic2 = 1; ic2 <= _e6; ++ic2) {
      ic = index_ic(ic2);
      if (l_trunc_mlt(ic, i_ice)) {
        coefs_cond_mlt(ic, i_q) = (coefs_cond_mlt(ic, i_q) + coefs_melt(ic, i_q));
        coefs_cond_mlt(ic, i_t) = (coefs_cond_mlt(ic, i_t) + coefs_melt(ic, i_t));
        coefs_cond_mlt(ic, i_0) = (coefs_cond_mlt(ic, i_0) + coefs_melt(ic, i_0));
        coefs_q_vap(ic, i_q) = (coefs_q_vap(ic, i_q) + coefs_melt(ic, i_q));
        coefs_q_vap(ic, i_t) = (coefs_q_vap(ic, i_t) + coefs_melt(ic, i_t));
        coefs_q_vap(ic, i_0) = (coefs_q_vap(ic, i_0) + coefs_melt(ic, i_0));
        lrcp = ((l_sub(ic) - l_fus(ic)) / cp_tot(ic));
        coefs_temp(ic, i_q) = (coefs_temp(ic, i_q) + (coefs_melt(ic, i_q) * lrcp));
        coefs_temp(ic, i_t) = (coefs_temp(ic, i_t) + (coefs_melt(ic, i_t) * lrcp));
        coefs_temp(ic, i_0) = (coefs_temp(ic, i_0) + (coefs_melt(ic, i_0) * lrcp));
        l_trunc_mlt(ic, i_ice) = false;
      }
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
