// solve_tq (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/solve_tq.hpp"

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

// solve_tq (solve_tq.f90 lines 30-327)
void solve_tq(int n_points, lg l_full_do, float* ref_temp_p, float* qsat_liq_ref_p, float* coefs_temp_p, float* coefs_q_vap_p, float* temperature_p, float* q_vap_p, float* imp_temp_p, float* imp_q_vap_p, float* kq_cond_p, float* kt_cond_p, float* coefs_cond_p, float* coefs_cond_m_p, float* coefs_melt_p, int* nc_p, int* index_ic_p) {
  using comorph_constants_mod::one;
  using comorph_constants_mod::sqrt_min_delta;
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::n_cond_species_liq;
  using phase_change_coefs_mod::n_coefs;
  using phase_change_coefs_mod::i_q;
  using phase_change_coefs_mod::i_t;
  using phase_change_coefs_mod::i_0;
  V1<float> ref_temp{ref_temp_p, 1};
  V1<float> qsat_liq_ref{qsat_liq_ref_p, 1};
  V2<float> coefs_temp{coefs_temp_p, 1, (n_points), 1, (n_coefs)};
  V2<float> coefs_q_vap{coefs_q_vap_p, 1, (n_points), 1, (n_coefs)};
  V1<float> temperature{temperature_p, 1};
  V1<float> q_vap{q_vap_p, 1};
  V1<float> imp_temp{imp_temp_p, 1};
  V1<float> imp_q_vap{imp_q_vap_p, 1};
  V2<float> kq_cond{kq_cond_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> kt_cond{kt_cond_p, 1, (n_points), 1, (n_cond_species)};
  V3<float> coefs_cond{coefs_cond_p, 1, (n_points), 1, (n_coefs), 1, (n_cond_species)};
  V3<float> coefs_cond_m{coefs_cond_m_p, 1, (n_points), 1, (n_coefs), (n_cond_species_liq + 1), (n_cond_species) - ((n_cond_species_liq + 1)) + 1};
  V3<float> coefs_melt{coefs_melt_p, 1, (n_points), 1, (n_coefs), (n_cond_species_liq + 1), (n_cond_species) - ((n_cond_species_liq + 1)) + 1};
  V1<int> index_ic{index_ic_p, 1};
  [[maybe_unused]] int nc_neg = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic_neg(1, n_points);
  [[maybe_unused]] float alpha = uninit_value<float>();
  [[maybe_unused]] float a = uninit_value<float>();
  [[maybe_unused]] float b = uninit_value<float>();
  [[maybe_unused]] float c = uninit_value<float>();
  [[maybe_unused]] A1<float> work(1, n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_coef = uninit_value<int>();
  [[maybe_unused]] int i_cond = uninit_value<int>();
  if (l_full_do) {
    nc_neg = 0;
    { const int _e1 = n_points;
    for (ic = 1; ic <= _e1; ++ic) {
      if ((coefs_temp(ic, i_t) > (one - sqrt_min_delta))) {
        nc_neg = (nc_neg + 1);
        index_ic_neg(nc_neg) = ic;
      }
    } }
  } else {
    nc_neg = 0;
    { const int _e2 = (*nc_p);
    for (ic2 = 1; ic2 <= _e2; ++ic2) {
      ic = index_ic(ic2);
      if ((coefs_temp(ic, i_t) > (one - sqrt_min_delta))) {
        nc_neg = (nc_neg + 1);
        index_ic_neg(nc_neg) = ic;
      }
    } }
  }
  if ((nc_neg > 0)) {
    throw std::runtime_error("solve_tq: lines 139-166 not ported (not run in the BOMEX reference)");
  }
  if (l_full_do) {
    { const int _e3 = n_points;
    for (ic = 1; ic <= _e3; ++ic) {
      work(ic) = ((one + coefs_q_vap(ic, i_q)) - coefs_temp(ic, i_t));
    } }
    { const int _e4 = n_points;
    for (ic = 1; ic <= _e4; ++ic) {
      imp_q_vap(ic) = (work(ic) + (((coefs_q_vap(ic, i_t) * coefs_temp(ic, i_q)) - (coefs_q_vap(ic, i_q) * coefs_temp(ic, i_t)))));
    } }
    nc_neg = 0;
    { const int _e5 = n_points;
    for (ic = 1; ic <= _e5; ++ic) {
      if ((imp_q_vap(ic) < (sqrt_min_delta * work(ic)))) {
        nc_neg = (nc_neg + 1);
        index_ic_neg(nc_neg) = ic;
      }
    } }
  } else {
    { const int _e6 = (*nc_p);
    for (ic2 = 1; ic2 <= _e6; ++ic2) {
      ic = index_ic(ic2);
      work(ic) = ((one + coefs_q_vap(ic, i_q)) - coefs_temp(ic, i_t));
      imp_q_vap(ic) = (work(ic) + (((coefs_q_vap(ic, i_t) * coefs_temp(ic, i_q)) - (coefs_q_vap(ic, i_q) * coefs_temp(ic, i_t)))));
    } }
    nc_neg = 0;
    { const int _e7 = (*nc_p);
    for (ic2 = 1; ic2 <= _e7; ++ic2) {
      ic = index_ic(ic2);
      if ((imp_q_vap(ic) < (sqrt_min_delta * work(ic)))) {
        nc_neg = (nc_neg + 1);
        index_ic_neg(nc_neg) = ic;
      }
    } }
  }
  if ((nc_neg > 0)) {
    throw std::runtime_error("solve_tq: lines 225-269 not ported (not run in the BOMEX reference)");
  }
  if (l_full_do) {
    { const int _e8 = n_points;
    for (ic = 1; ic <= _e8; ++ic) {
      imp_q_vap(ic) = (((((((q_vap(ic) - qsat_liq_ref(ic)) - coefs_q_vap(ic, i_0))) * ((one - coefs_temp(ic, i_t)))) - ((((temperature(ic) - ref_temp(ic)) + coefs_temp(ic, i_0))) * coefs_q_vap(ic, i_t)))) / imp_q_vap(ic));
    } }
    { const int _e9 = n_points;
    for (ic = 1; ic <= _e9; ++ic) {
      imp_temp(ic) = (((((temperature(ic) - ref_temp(ic)) + coefs_temp(ic, i_0)) + (coefs_temp(ic, i_q) * imp_q_vap(ic)))) / ((one - coefs_temp(ic, i_t))));
    } }
  } else {
    { const int _e10 = (*nc_p);
    for (ic2 = 1; ic2 <= _e10; ++ic2) {
      ic = index_ic(ic2);
      imp_q_vap(ic) = (((((((q_vap(ic) - qsat_liq_ref(ic)) - coefs_q_vap(ic, i_0))) * ((one - coefs_temp(ic, i_t)))) - ((((temperature(ic) - ref_temp(ic)) + coefs_temp(ic, i_0))) * coefs_q_vap(ic, i_t)))) / imp_q_vap(ic));
      imp_temp(ic) = (((((temperature(ic) - ref_temp(ic)) + coefs_temp(ic, i_0)) + (coefs_temp(ic, i_q) * imp_q_vap(ic)))) / ((one - coefs_temp(ic, i_t))));
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
