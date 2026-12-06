// ice_nucleation (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "physics/comorph/gen/ice_nucleation.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"

namespace lfric::physics::cm {

// ice_nucleation (ice_nucleation.f90 lines 35-244)
void ice_nucleation(int n_points, int& nc_liq, int* index_ic_liq_p, int& nc_ice, int* index_ic_ice_p, float* ref_temp_p, float* q_liq_p, float* q_ice_p, float* temperature_p, float* cp_tot_p, float* dq_frz_tot_p, lg l_diags, int i_liq, int i_ice, moist_proc_diags_type& moist_proc_diags, int n_points_diag, int n_diags, float* diags_super_p) {
  V1<int> index_ic_liq{index_ic_liq_p, 1};
  V1<int> index_ic_ice{index_ic_ice_p, 1};
  V1<float> ref_temp{ref_temp_p, 1};
  V1<float> q_liq{q_liq_p, 1};
  V1<float> q_ice{q_ice_p, 1};
  V1<float> temperature{temperature_p, 1};
  V1<float> cp_tot{cp_tot_p, 1};
  V1<float> dq_frz_tot{dq_frz_tot_p, 1};
  V2<float> diags_super{diags_super_p, 1, (n_points_diag), 1, (n_diags)};
  [[maybe_unused]] A1<float> dq_frz(1, n_points);
  [[maybe_unused]] int nc_frz = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic_frz(1, n_points);
  [[maybe_unused]] lg l_full_frz = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_frz_where_no_ice = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int nc_tmp = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_super = uninit_value<int>();
  throw std::runtime_error("ice_nucleation: lines 121-243 not ported (not run in the BOMEX reference)");
}

}  // namespace lfric::physics::cm
