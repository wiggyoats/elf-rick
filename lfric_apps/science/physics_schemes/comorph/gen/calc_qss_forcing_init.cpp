// calc_qss_forcing_init (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_qss_forcing_init.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/grid_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/lat_heat_mod.hpp"
#include "science/physics_schemes/comorph/gen/dry_adiabat.hpp"
#include "science/physics_schemes/comorph/gen/set_cp_tot.hpp"
#include "science/physics_schemes/comorph/gen/lat_heat_mod.hpp"

namespace lfric::physics::cm {

// calc_qss_forcing_init (calc_qss_forcing_init.f90 lines 40-197)
void calc_qss_forcing_init(int n_points, int n_points_super, int nc, int* index_ic_p, float* dqsatdt_p, float* init_mass_p, float* fields_par_p, float* pert_tl_p, float* pert_qt_p, float* grid_k_p, float* grid_kpdk_p, float* fields_kpdk_p, float* qss_forc_p) {
  using fields_type_mod::n_fields;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_qc_first;
  using fields_type_mod::i_qc_last;
  using fields_type_mod::i_q_cl;
  using grid_type_mod::n_grid;
  using grid_type_mod::i_pressure;
  using lat_heat_mod::i_phase_change_evp;
  V1<int> index_ic{index_ic_p, 1};
  V1<float> dqsatdt{dqsatdt_p, 1};
  V1<float> init_mass{init_mass_p, 1};
  V2<float> fields_par{fields_par_p, 1, (n_points), i_temperature, (n_fields) - (i_temperature) + 1};
  V1<float> pert_tl{pert_tl_p, 1};
  V1<float> pert_qt{pert_qt_p, 1};
  V2<float> grid_k{grid_k_p, 1, (n_points_super), 1, (n_grid)};
  V2<float> grid_kpdk{grid_kpdk_p, 1, (n_points_super), 1, (n_grid)};
  V2<float> fields_kpdk{fields_kpdk_p, 1, (n_points_super), 1, (n_fields)};
  V1<float> qss_forc{qss_forc_p, 1};
  [[maybe_unused]] A1<float> pressure_k(1, nc);
  [[maybe_unused]] A1<float> pressure_kpdk(1, nc);
  [[maybe_unused]] A2<float> fields_kpdk_cmpr(1, nc, i_temperature, i_qc_last);
  [[maybe_unused]] A2<float> fields_init(1, nc, i_temperature, i_q_vap);
  [[maybe_unused]] A1<float> cp_tot(1, nc);
  [[maybe_unused]] float qw_forc = uninit_value<float>();
  [[maybe_unused]] float tl_forc = uninit_value<float>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  { const int _e1 = nc;
  for (ic2 = 1; ic2 <= _e1; ++ic2) {
    ic = index_ic(ic2);
    pressure_k(ic2) = grid_k(ic, i_pressure);
    pressure_kpdk(ic2) = grid_kpdk(ic, i_pressure);
  } }
  { const int _e2 = i_qc_last;
  for (i_field = i_temperature; i_field <= _e2; ++i_field) {
    { const int _e3 = nc;
    for (ic2 = 1; ic2 <= _e3; ++ic2) {
      ic = index_ic(ic2);
      fields_kpdk_cmpr(ic2, i_field) = fields_kpdk(ic, i_field);
    } }
  } }
  dry_adiabat(nc, nc, ptr(pressure_kpdk), ptr(pressure_k), &fields_kpdk_cmpr(1, i_q_vap), &fields_kpdk_cmpr(1, i_qc_first), &fields_kpdk_cmpr(1, i_temperature));
  set_cp_tot(nc, nc, &fields_kpdk_cmpr(1, i_q_vap), &fields_kpdk_cmpr(1, i_qc_first), ptr(cp_tot));
  lat_heat_incr(nc, nc, i_phase_change_evp, ptr(cp_tot), &fields_kpdk_cmpr(1, i_temperature), nullptr, nullptr, &fields_kpdk_cmpr(1, i_q_cl));
  { const int _e4 = nc;
  for (ic2 = 1; ic2 <= _e4; ++ic2) {
    fields_kpdk_cmpr(ic2, i_q_vap) = (fields_kpdk_cmpr(ic2, i_q_vap) + fields_kpdk_cmpr(ic2, i_q_cl));
  } }
  { const int _e5 = nc;
  for (ic2 = 1; ic2 <= _e5; ++ic2) {
    fields_init(ic2, i_temperature) = (fields_par(ic2, i_temperature) + pert_tl(ic2));
    fields_init(ic2, i_q_vap) = (fields_par(ic2, i_q_vap) + pert_qt(ic2));
  } }
  set_cp_tot(nc, n_points, &fields_init(1, i_q_vap), &fields_par(1, i_qc_first), ptr(cp_tot));
  lat_heat_incr(nc, nc, i_phase_change_evp, ptr(cp_tot), &fields_init(1, i_temperature), nullptr, nullptr, &fields_par(1, i_q_cl));
  { const int _e6 = nc;
  for (ic2 = 1; ic2 <= _e6; ++ic2) {
    fields_init(ic2, i_q_vap) = (fields_init(ic2, i_q_vap) + fields_par(ic2, i_q_cl));
  } }
  { const int _e7 = nc;
  for (ic2 = 1; ic2 <= _e7; ++ic2) {
    ic = index_ic(ic2);
    qw_forc = (fields_kpdk_cmpr(ic2, i_q_vap) - fields_init(ic2, i_q_vap));
    tl_forc = (fields_kpdk_cmpr(ic2, i_temperature) - fields_init(ic2, i_temperature));
    qss_forc(ic) = (qss_forc(ic) + (init_mass(ic2) * ((qw_forc - (dqsatdt(ic) * tl_forc)))));
  } }
  return;
}

}  // namespace lfric::physics::cm
