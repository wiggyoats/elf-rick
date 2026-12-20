// modify_coefs_liq (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/modify_coefs_liq.hpp"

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

// modify_coefs_liq (modify_coefs_liq.f90 lines 33-226)
void modify_coefs_liq(int n_points, int nc_cor, int* index_ic_cor_p, lg l_any_melt, int i_liq, float* l_con_p, float* cp_tot_p, float* q_cond_p, lg* l_melt_p, lg* l_trunc_mlt_p, float* coefs_melt_p, float* coefs_cond_p, float* coefs_temp_p, float* coefs_q_vap_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::n_cond_species_liq;
  using comorph_constants_mod::cond_params;
  using phase_change_coefs_mod::n_coefs;
  using phase_change_coefs_mod::i_q;
  using phase_change_coefs_mod::i_t;
  using phase_change_coefs_mod::i_0;
  V1<int> index_ic_cor{index_ic_cor_p, 1};
  V1<float> l_con{l_con_p, 1};
  V1<float> cp_tot{cp_tot_p, 1};
  V1<float> q_cond{q_cond_p, 1};
  V2<lg> l_melt{l_melt_p, 1, (n_points), (n_cond_species_liq + 1), (n_cond_species) - ((n_cond_species_liq + 1)) + 1};
  V2<lg> l_trunc_mlt{l_trunc_mlt_p, 1, (n_points), (n_cond_species_liq + 1), (n_cond_species) - ((n_cond_species_liq + 1)) + 1};
  V3<float> coefs_melt{coefs_melt_p, 1, (n_points), 1, (n_coefs), (n_cond_species_liq + 1), (n_cond_species) - ((n_cond_species_liq + 1)) + 1};
  V2<float> coefs_cond{coefs_cond_p, 1, (n_points), 1, (n_coefs)};
  V2<float> coefs_temp{coefs_temp_p, 1, (n_points), 1, (n_coefs)};
  V2<float> coefs_q_vap{coefs_q_vap_p, 1, (n_points), 1, (n_coefs)};
  [[maybe_unused]] A2<float> coefs_melt_source(1, nc_cor, 1, n_coefs);
  [[maybe_unused]] int nc_melt = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic_melt(1, nc_cor);
  [[maybe_unused]] float lrcp = uninit_value<float>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int ic3 = uninit_value<int>();
  [[maybe_unused]] int i_ice = uninit_value<int>();
  { const int _e1 = nc_cor;
  for (ic2 = 1; ic2 <= _e1; ++ic2) {
    ic = index_ic_cor(ic2);
    coefs_q_vap(ic, i_q) = (coefs_q_vap(ic, i_q) - coefs_cond(ic, i_q));
    coefs_q_vap(ic, i_t) = (coefs_q_vap(ic, i_t) - coefs_cond(ic, i_t));
    coefs_q_vap(ic, i_0) = (coefs_q_vap(ic, i_0) - coefs_cond(ic, i_0));
    lrcp = (l_con(ic) / cp_tot(ic));
    coefs_temp(ic, i_q) = (coefs_temp(ic, i_q) - (coefs_cond(ic, i_q) * lrcp));
    coefs_temp(ic, i_t) = (coefs_temp(ic, i_t) - (coefs_cond(ic, i_t) * lrcp));
    coefs_temp(ic, i_0) = (coefs_temp(ic, i_0) - (coefs_cond(ic, i_0) * lrcp));
  } }
  if (l_any_melt) {
    { const int _e2 = nc_cor;
    for (ic2 = 1; ic2 <= _e2; ++ic2) {
      coefs_melt_source(ic2, i_q) = zero;
      coefs_melt_source(ic2, i_t) = zero;
      coefs_melt_source(ic2, i_0) = zero;
    } }
    { const int _e3 = n_cond_species;
    for (i_ice = (n_cond_species_liq + 1); i_ice <= _e3; ++i_ice) {
      if ((cond_params(i_ice).pt->i_cond_frzmlt == i_liq)) {
        nc_melt = 0;
        { const int _e4 = nc_cor;
        for (ic2 = 1; ic2 <= _e4; ++ic2) {
          ic = index_ic_cor(ic2);
          if (l_melt(ic, i_ice)) {
            nc_melt = (nc_melt + 1);
            index_ic_melt(nc_melt) = ic2;
            l_trunc_mlt(ic, i_ice) = true;
          }
        } }
        if ((nc_melt > 0)) {
          { const int _e5 = nc_melt;
          for (ic3 = 1; ic3 <= _e5; ++ic3) {
            ic2 = index_ic_melt(ic3);
            ic = index_ic_cor(ic2);
            coefs_melt_source(ic2, i_q) = (coefs_melt_source(ic2, i_q) + coefs_melt(ic, i_q, i_ice));
            coefs_melt_source(ic2, i_t) = (coefs_melt_source(ic2, i_t) + coefs_melt(ic, i_t, i_ice));
            coefs_melt_source(ic2, i_0) = (coefs_melt_source(ic2, i_0) + coefs_melt(ic, i_0, i_ice));
          } }
        }
      }
    } }
    { const int _e6 = nc_cor;
    for (ic2 = 1; ic2 <= _e6; ++ic2) {
      ic = index_ic_cor(ic2);
      coefs_cond(ic, i_q) = (-coefs_melt_source(ic2, i_q));
      coefs_cond(ic, i_t) = (-coefs_melt_source(ic2, i_t));
      coefs_cond(ic, i_0) = ((-coefs_melt_source(ic2, i_0)) - q_cond(ic));
    } }
    { const int _e7 = nc_cor;
    for (ic2 = 1; ic2 <= _e7; ++ic2) {
      ic = index_ic_cor(ic2);
      coefs_q_vap(ic, i_q) = (coefs_q_vap(ic, i_q) + coefs_cond(ic, i_q));
      coefs_q_vap(ic, i_t) = (coefs_q_vap(ic, i_t) + coefs_cond(ic, i_t));
      coefs_q_vap(ic, i_0) = (coefs_q_vap(ic, i_0) + coefs_cond(ic, i_0));
      lrcp = (l_con(ic) / cp_tot(ic));
      coefs_temp(ic, i_q) = (coefs_temp(ic, i_q) + (coefs_cond(ic, i_q) * lrcp));
      coefs_temp(ic, i_t) = (coefs_temp(ic, i_t) + (coefs_cond(ic, i_t) * lrcp));
      coefs_temp(ic, i_0) = (coefs_temp(ic, i_0) + (coefs_cond(ic, i_0) * lrcp));
    } }
  } else {
    { const int _e8 = nc_cor;
    for (ic2 = 1; ic2 <= _e8; ++ic2) {
      ic = index_ic_cor(ic2);
      coefs_cond(ic, i_q) = zero;
      coefs_cond(ic, i_t) = zero;
      coefs_cond(ic, i_0) = (-q_cond(ic));
    } }
    { const int _e9 = nc_cor;
    for (ic2 = 1; ic2 <= _e9; ++ic2) {
      ic = index_ic_cor(ic2);
      coefs_q_vap(ic, i_0) = (coefs_q_vap(ic, i_0) + coefs_cond(ic, i_0));
      lrcp = (l_con(ic) / cp_tot(ic));
      coefs_temp(ic, i_0) = (coefs_temp(ic, i_0) + (coefs_cond(ic, i_0) * lrcp));
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
