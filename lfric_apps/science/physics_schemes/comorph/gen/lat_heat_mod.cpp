// lat_heat_mod (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/lat_heat_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/lat_heat_mod.hpp"

namespace lfric::physics::cm {

// lat_heat_incr (lat_heat_mod.f90 lines 140-306)
void lat_heat_incr(int n_points, int nc, int i_phase_change, float* cp_tot_p, float* temperature_p, int* index_ic_p, float* dq_cmpr_p, float* dq_p) {
  using comorph_constants_mod::cp_vap;
  using comorph_constants_mod::cp_liq;
  using comorph_constants_mod::cp_ice;
  using comorph_constants_mod::l_con_ref;
  using comorph_constants_mod::l_sub_ref;
  using comorph_constants_mod::l_fus_ref;
  using comorph_constants_mod::ref_temp_l;
  using lat_heat_mod::i_phase_change_none;
  using lat_heat_mod::i_phase_change_con;
  using lat_heat_mod::i_phase_change_evp;
  using lat_heat_mod::i_phase_change_dep;
  using lat_heat_mod::i_phase_change_sub;
  using lat_heat_mod::i_phase_change_frz;
  using lat_heat_mod::i_phase_change_mlt;
  V1<float> cp_tot{cp_tot_p, 1};
  V1<float> temperature{temperature_p, 1};
  V1<int> index_ic{index_ic_p, 1};
  V1<float> dq_cmpr{dq_cmpr_p, 1};
  V1<float> dq{dq_p, 1};
  const std::string routinename = "LAT_HEAT_INCR";
  [[maybe_unused]] float cp_a = uninit_value<float>();
  [[maybe_unused]] float cp_b = uninit_value<float>();
  [[maybe_unused]] float l_ref = uninit_value<float>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  { const auto _c1 = i_phase_change;
  if (_c1 == i_phase_change_none) {
    return;
  }
  else if (_c1 == i_phase_change_con) {
    cp_a = cp_vap;
    cp_b = cp_liq;
    l_ref = l_con_ref;
  }
  else if (_c1 == i_phase_change_evp) {
    cp_a = cp_liq;
    cp_b = cp_vap;
    l_ref = (-l_con_ref);
  }
  else if (_c1 == i_phase_change_dep) {
    cp_a = cp_vap;
    cp_b = cp_ice;
    l_ref = l_sub_ref;
  }
  else if (_c1 == i_phase_change_sub) {
    cp_a = cp_ice;
    cp_b = cp_vap;
    l_ref = (-l_sub_ref);
  }
  else if (_c1 == i_phase_change_frz) {
    cp_a = cp_liq;
    cp_b = cp_ice;
    l_ref = l_fus_ref;
  }
  else if (_c1 == i_phase_change_mlt) {
    cp_a = cp_ice;
    cp_b = cp_liq;
    l_ref = (-l_fus_ref);
  }
  }
  if (((dq_p != nullptr) && ((!(index_ic_p != nullptr))))) {
    { const int _e2 = n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      cp_tot(ic) = (cp_tot(ic) + (dq(ic) * ((cp_b - cp_a))));
    } }
    { const int _e3 = n_points;
    for (ic = 1; ic <= _e3; ++ic) {
      temperature(ic) = (temperature(ic) + (((((l_ref - (((cp_b - cp_a)) * ((temperature(ic) - ref_temp_l))))) / cp_tot(ic))) * dq(ic)));
    } }
  } else if (((dq_p != nullptr) && (index_ic_p != nullptr))) {
    { const int _e4 = nc;
    for (ic2 = 1; ic2 <= _e4; ++ic2) {
      ic = index_ic(ic2);
      cp_tot(ic) = (cp_tot(ic) + (dq(ic) * ((cp_b - cp_a))));
      temperature(ic) = (temperature(ic) + (((((l_ref - (((cp_b - cp_a)) * ((temperature(ic) - ref_temp_l))))) / cp_tot(ic))) * dq(ic)));
    } }
  } else if (((dq_cmpr_p != nullptr) && (index_ic_p != nullptr))) {
    throw std::runtime_error("lat_heat_incr: lines 285-293 not ported (not run in the BOMEX reference)");
  } else {
    throw std::runtime_error("lat_heat_incr: lines 298-301 not ported (not run in the BOMEX reference)");
  }
  return;
}

// set_l_con (lat_heat_mod.f90 lines 46-71)
void set_l_con(int n_points, float* temperature_p, float* l_con_p) {
  using comorph_constants_mod::l_con_ref;
  using comorph_constants_mod::ref_temp_l;
  using comorph_constants_mod::cp_vap;
  using comorph_constants_mod::cp_liq;
  V1<float> temperature{temperature_p, 1};
  V1<float> l_con{l_con_p, 1};
  [[maybe_unused]] int ic = uninit_value<int>();
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    l_con(ic) = (l_con_ref - (((cp_liq - cp_vap)) * ((temperature(ic) - ref_temp_l))));
  } }
  return;
}

// set_l_sub (lat_heat_mod.f90 lines 77-102)
void set_l_sub(int n_points, float* temperature_p, float* l_sub_p) {
  using comorph_constants_mod::l_sub_ref;
  using comorph_constants_mod::ref_temp_l;
  using comorph_constants_mod::cp_vap;
  using comorph_constants_mod::cp_ice;
  V1<float> temperature{temperature_p, 1};
  V1<float> l_sub{l_sub_p, 1};
  [[maybe_unused]] int ic = uninit_value<int>();
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    l_sub(ic) = (l_sub_ref - (((cp_ice - cp_vap)) * ((temperature(ic) - ref_temp_l))));
  } }
  return;
}

// set_l_fus (lat_heat_mod.f90 lines 108-133)
void set_l_fus(int n_points, float* temperature_p, float* l_fus_p) {
  using comorph_constants_mod::l_fus_ref;
  using comorph_constants_mod::ref_temp_l;
  using comorph_constants_mod::cp_liq;
  using comorph_constants_mod::cp_ice;
  V1<float> temperature{temperature_p, 1};
  V1<float> l_fus{l_fus_p, 1};
  [[maybe_unused]] int ic = uninit_value<int>();
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    l_fus(ic) = (l_fus_ref - (((cp_ice - cp_liq)) * ((temperature(ic) - ref_temp_l))));
  } }
  return;
}

}  // namespace lfric::physics::cm
