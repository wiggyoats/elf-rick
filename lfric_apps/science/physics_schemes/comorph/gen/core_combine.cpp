// core_combine (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/core_combine.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/calc_virt_temp.hpp"

namespace lfric::physics::cm {

// core_combine (core_combine.f90 lines 34-166)
void core_combine(int n_points_a, int n_points_m, int* index_ic_p, int n_points_super_a, int n_points_super_m, int i_field_first, int i_field_last, lg l_down, float* core_a_fields_p, float* core_m_fields_p, float* edge_a_virt_temp_p, float* edge_m_virt_temp_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_qc_first;
  V1<int> index_ic{index_ic_p, 1};
  V2<float> core_a_fields{core_a_fields_p, 1, (n_points_super_a), i_field_first, (i_field_last) - (i_field_first) + 1};
  V2<float> core_m_fields{core_m_fields_p, 1, (n_points_super_m), i_field_first, (i_field_last) - (i_field_first) + 1};
  V1<float> edge_a_virt_temp{edge_a_virt_temp_p, 1};
  V1<float> edge_m_virt_temp{edge_m_virt_temp_p, 1};
  [[maybe_unused]] A1<float> weight_core_a(1, n_points_a);
  [[maybe_unused]] A1<float> weight_core_m(1, n_points_a);
  [[maybe_unused]] A1<float> core_a_virt_temp(1, n_points_a);
  [[maybe_unused]] A1<float> core_m_virt_temp(1, n_points_m);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  calc_virt_temp(n_points_a, n_points_super_a, &core_a_fields(1, i_temperature), &core_a_fields(1, i_q_vap), &core_a_fields(1, i_qc_first), ptr(core_a_virt_temp));
  calc_virt_temp(n_points_m, n_points_super_m, &core_m_fields(1, i_temperature), &core_m_fields(1, i_q_vap), &core_m_fields(1, i_qc_first), ptr(core_m_virt_temp));
  if (l_down) {
    { const int _e1 = n_points_a;
    for (ic = 1; ic <= _e1; ++ic) {
      ic2 = index_ic(ic);
      if (((core_a_virt_temp(ic) <= core_m_virt_temp(ic2)) || ((!(core_m_virt_temp(ic2) > zero))))) {
        weight_core_a(ic) = one;
        weight_core_m(ic) = zero;
      } else {
        weight_core_a(ic) = zero;
        weight_core_m(ic) = one;
      }
      if (((edge_a_virt_temp(ic) > edge_m_virt_temp(ic2)) || ((!(edge_m_virt_temp(ic2) > zero))))) {
        edge_m_virt_temp(ic2) = edge_a_virt_temp(ic);
      }
    } }
  } else {
    { const int _e2 = n_points_a;
    for (ic = 1; ic <= _e2; ++ic) {
      ic2 = index_ic(ic);
      if (((core_a_virt_temp(ic) >= core_m_virt_temp(ic2)) || ((!(core_m_virt_temp(ic2) > zero))))) {
        weight_core_a(ic) = one;
        weight_core_m(ic) = zero;
      } else {
        weight_core_a(ic) = zero;
        weight_core_m(ic) = one;
      }
      if (((edge_a_virt_temp(ic) < edge_m_virt_temp(ic2)) || ((!(edge_m_virt_temp(ic2) > zero))))) {
        edge_m_virt_temp(ic2) = edge_a_virt_temp(ic);
      }
    } }
  }
  { const int _e3 = i_field_last;
  for (i_field = i_field_first; i_field <= _e3; ++i_field) {
    { const int _e4 = n_points_a;
    for (ic = 1; ic <= _e4; ++ic) {
      ic2 = index_ic(ic);
      core_m_fields(ic2, i_field) = ((weight_core_m(ic) * core_m_fields(ic2, i_field)) + (weight_core_a(ic) * core_a_fields(ic, i_field)));
    } }
  } }
  return;
}

}  // namespace lfric::physics::cm
