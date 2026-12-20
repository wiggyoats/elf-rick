// ice_nucleation (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/ice_nucleation.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/lat_heat_mod.hpp"
#include "science/physics_schemes/comorph/gen/lat_heat_mod.hpp"

namespace lfric::physics::cm {

// ice_nucleation (ice_nucleation.f90 lines 35-244)
void ice_nucleation(int n_points, int& nc_liq, int* index_ic_liq_p, int& nc_ice, int* index_ic_ice_p, float* ref_temp_p, float* q_liq_p, float* q_ice_p, float* temperature_p, float* cp_tot_p, float* dq_frz_tot_p, lg l_diags, int i_liq, int i_ice, moist_proc_diags_type& moist_proc_diags, int n_points_diag, int n_diags, float* diags_super_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::homnuc_temp;
  using comorph_constants_mod::hetnuc_temp;
  using comorph_constants_mod::q_activate;
  using lat_heat_mod::i_phase_change_frz;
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
  l_full_frz = false;
  l_frz_where_no_ice = false;
  nc_frz = 0;
  { const int _e1 = nc_liq;
  for (ic2 = 1; ic2 <= _e1; ++ic2) {
    ic = index_ic_liq(ic2);
    dq_frz(ic) = zero;
    if ((ref_temp(ic) < homnuc_temp)) {
      nc_frz = (nc_frz + 1);
      index_ic_frz(nc_frz) = ic;
      if ((!(q_ice(ic) > zero))) l_frz_where_no_ice = true;
    }
  } }
  if ((nc_frz > 0)) {
    { const int _e2 = nc_frz;
    for (ic2 = 1; ic2 <= _e2; ++ic2) {
      ic = index_ic_frz(ic2);
      dq_frz(ic) = q_liq(ic);
      q_ice(ic) = (q_ice(ic) + dq_frz(ic));
      q_liq(ic) = zero;
      l_full_frz = true;
      dq_frz_tot(ic) = (dq_frz_tot(ic) + dq_frz(ic));
    } }
    lat_heat_incr(n_points, nc_frz, i_phase_change_frz, ptr(cp_tot), ptr(temperature), ptr(index_ic_frz), nullptr, ptr(dq_frz));
  }
  { const int _e3 = nc_liq;
  for (ic2 = 1; ic2 <= _e3; ++ic2) {
    ic = index_ic_liq(ic2);
    if (((ref_temp(ic) <= hetnuc_temp) && ((!(q_ice(ic) > zero))))) {
      q_ice(ic) = q_activate;
      dq_frz(ic) = q_activate;
      l_frz_where_no_ice = true;
    }
  } }
  if (l_diags) {
    if (((nc_frz > 0) || l_frz_where_no_ice)) {
      if (moist_proc_diags.diags_cond(i_liq).pt->dq_frzmlt.flag) {
        throw std::runtime_error("ice_nucleation: lines 194-199 not ported (not run in the BOMEX reference)");
      }
      if (moist_proc_diags.diags_cond(i_ice).pt->dq_frzmlt.flag) {
        throw std::runtime_error("ice_nucleation: lines 205-210 not ported (not run in the BOMEX reference)");
      }
    }
  }
  if (l_full_frz) {
    nc_tmp = nc_liq;
    nc_liq = 0;
    { const int _e4 = nc_tmp;
    for (ic2 = 1; ic2 <= _e4; ++ic2) {
      ic = index_ic_liq(ic2);
      if ((q_liq(ic) > zero)) {
        nc_liq = (nc_liq + 1);
        index_ic_liq(nc_liq) = ic;
      }
    } }
  }
  if (l_frz_where_no_ice) {
    nc_ice = 0;
    { const int _e5 = n_points;
    for (ic = 1; ic <= _e5; ++ic) {
      if ((q_ice(ic) > zero)) {
        nc_ice = (nc_ice + 1);
        index_ic_ice(nc_ice) = ic;
      }
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
