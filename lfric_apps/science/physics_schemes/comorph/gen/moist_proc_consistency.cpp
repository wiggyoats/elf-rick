// moist_proc_consistency (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/moist_proc_consistency.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/linear_qs_mod.hpp"
#include "science/physics_schemes/comorph/modules/phase_change_coefs_mod.hpp"

namespace lfric::physics::cm {

// moist_proc_consistency_1 (moist_proc_consistency.f90 lines 37-246)
void moist_proc_consistency_1(cmpr_type& cmpr, int k, std::string call_string, int* nc_p, int* index_ic_p, lg* l_full_do_p, float* linear_qs_p, float* imp_temp_p, float* imp_q_vap_p, float* coefs_cond_p, float* kq_cond_p, float* dq_cond_p) {
  using comorph_constants_mod::n_cond_species;
  using linear_qs_mod::n_linear_qs_fields;
  using phase_change_coefs_mod::n_coefs;
  V1<int> nc{nc_p, 1};
  V2<int> index_ic{index_ic_p, 1, (cmpr.n_points), 1, (n_cond_species)};
  V1<lg> l_full_do{l_full_do_p, 1};
  V2<float> linear_qs{linear_qs_p, 1, (cmpr.n_points), 1, (n_linear_qs_fields)};
  V1<float> imp_temp{imp_temp_p, 1};
  V1<float> imp_q_vap{imp_q_vap_p, 1};
  V3<float> coefs_cond{coefs_cond_p, 1, (cmpr.n_points), 1, (n_coefs), 1, (n_cond_species)};
  V2<float> kq_cond{kq_cond_p, 1, (cmpr.n_points), 1, (n_cond_species)};
  V2<float> dq_cond{dq_cond_p, 1, (cmpr.n_points), 1, (n_cond_species)};
  const int n_terms = 7;
  const float tolerance = 10.0f;
  [[maybe_unused]] A1<float> cond_temp(1, cmpr.n_points);
  [[maybe_unused]] A1<float> dq_error(1, cmpr.n_points);
  [[maybe_unused]] A1<float> max_error(1, cmpr.n_points);
  [[maybe_unused]] A1<float> terms(1, n_terms);
  [[maybe_unused]] lg l_ice = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int i_qsat = uninit_value<int>();
  [[maybe_unused]] int i_dqsatdt = uninit_value<int>();
  [[maybe_unused]] A1<lg> l_bad(1, cmpr.n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_cond = uninit_value<int>();
  throw std::runtime_error("moist_proc_consistency_1: lines 135-245 not ported (not run in the BOMEX reference)");
}

// moist_proc_consistency_2 (moist_proc_consistency.f90 lines 253-442)
void moist_proc_consistency_2(cmpr_type& cmpr, int k, std::string call_string, float* imp_temp_p, float* imp_q_vap_p, float* temperature_p, float* q_vap_p, float* ref_temp_p, float* qsat_liq_ref_p, float* dq_cond_p, float* dq_melt_p, float* cp_tot_p) {
  using comorph_constants_mod::min_delta;
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::n_cond_species_liq;
  V1<float> imp_temp{imp_temp_p, 1};
  V1<float> imp_q_vap{imp_q_vap_p, 1};
  V1<float> temperature{temperature_p, 1};
  V1<float> q_vap{q_vap_p, 1};
  V1<float> ref_temp{ref_temp_p, 1};
  V1<float> qsat_liq_ref{qsat_liq_ref_p, 1};
  V2<float> dq_cond{dq_cond_p, 1, (cmpr.n_points), 1, (n_cond_species)};
  V2<float> dq_melt{dq_melt_p, 1, (cmpr.n_points), (n_cond_species_liq + 1), (n_cond_species) - ((n_cond_species_liq + 1)) + 1};
  V1<float> cp_tot{cp_tot_p, 1};
  const float tolerance_1 = 0.01f;
  const float tolerance_2 = (10.0f * min_delta);
  [[maybe_unused]] A1<float> delta(1, cmpr.n_points);
  [[maybe_unused]] A1<float> work(1, cmpr.n_points);
  [[maybe_unused]] A1<float> max_error(1, cmpr.n_points);
  [[maybe_unused]] A1<float> final_error(1, cmpr.n_points);
  [[maybe_unused]] A1<lg> l_bad(1, cmpr.n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_cond = uninit_value<int>();
  throw std::runtime_error("moist_proc_consistency_2: lines 333-441 not ported (not run in the BOMEX reference)");
}

}  // namespace lfric::physics::cm
