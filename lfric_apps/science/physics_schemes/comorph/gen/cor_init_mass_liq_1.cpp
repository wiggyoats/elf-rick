// cor_init_mass_liq_1 (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/cor_init_mass_liq_1.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/grid_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/calc_qss_forcing_init.hpp"

namespace lfric::physics::cm {

// cor_init_mass_liq_1 (cor_init_mass_liq_1.f90 lines 32-259)
void cor_init_mass_liq_1(int n_points, int n_points_super, int nc_up, int* index_ic_up_p, int nc_dn, int* index_ic_dn_p, float* frac_r_k_p, float* layer_mass_k_p, float* q_cl_loc_k_p, float* cp_tot_p, float* l_con_p, float* dqsatdt_p, float* dqsatdt_t_p, float* fields_par_up_p, float* fields_par_dn_p, float* pert_tl_up_t_p, float* pert_qt_up_t_p, float* pert_tl_dn_t_p, float* pert_qt_dn_t_p, float* grid_km1_p, float* grid_k_p, float* grid_kp1_p, float* fields_km1_p, float* fields_kp1_p, float* init_mass_up_t_p, float* init_mass_dn_t_p, float* imp_coef_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::two;
  using comorph_constants_mod::sqrt_min_float;
  using comorph_constants_mod::n_updraft_types;
  using comorph_constants_mod::n_dndraft_types;
  using comorph_constants_mod::comorph_timestep;
  using fields_type_mod::n_fields;
  using fields_type_mod::i_temperature;
  using grid_type_mod::n_grid;
  V1<int> index_ic_up{index_ic_up_p, 1};
  V1<int> index_ic_dn{index_ic_dn_p, 1};
  V1<float> frac_r_k{frac_r_k_p, 1};
  V1<float> layer_mass_k{layer_mass_k_p, 1};
  V1<float> q_cl_loc_k{q_cl_loc_k_p, 1};
  V1<float> cp_tot{cp_tot_p, 1};
  V1<float> l_con{l_con_p, 1};
  V1<float> dqsatdt{dqsatdt_p, 1};
  V1<float> dqsatdt_t{dqsatdt_t_p, 1};
  V2<float> fields_par_up{fields_par_up_p, 1, (n_points), i_temperature, (n_fields) - (i_temperature) + 1};
  V2<float> fields_par_dn{fields_par_dn_p, 1, (n_points), i_temperature, (n_fields) - (i_temperature) + 1};
  V2<float> pert_tl_up_t{pert_tl_up_t_p, 1, (n_points), 1, (n_updraft_types)};
  V2<float> pert_qt_up_t{pert_qt_up_t_p, 1, (n_points), 1, (n_updraft_types)};
  V2<float> pert_tl_dn_t{pert_tl_dn_t_p, 1, (n_points), 1, (n_dndraft_types)};
  V2<float> pert_qt_dn_t{pert_qt_dn_t_p, 1, (n_points), 1, (n_dndraft_types)};
  V2<float> grid_km1{grid_km1_p, 1, (n_points_super), 1, (n_grid)};
  V2<float> grid_k{grid_k_p, 1, (n_points_super), 1, (n_grid)};
  V2<float> grid_kp1{grid_kp1_p, 1, (n_points_super), 1, (n_grid)};
  V2<float> fields_km1{fields_km1_p, 1, (n_points_super), 1, (n_fields)};
  V2<float> fields_kp1{fields_kp1_p, 1, (n_points_super), 1, (n_fields)};
  V2<float> init_mass_up_t{init_mass_up_t_p, 1, (n_points), 1, (n_updraft_types)};
  V2<float> init_mass_dn_t{init_mass_dn_t_p, 1, (n_points), 1, (n_dndraft_types)};
  V1<float> imp_coef{imp_coef_p, 1};
  [[maybe_unused]] A1<float> mass_forc(1, n_points);
  [[maybe_unused]] A1<float> qss_forc(1, n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_type = uninit_value<int>();
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    mass_forc(ic) = zero;
    qss_forc(ic) = zero;
  } }
  if ((nc_up > 0)) {
    { const int _e2 = n_updraft_types;
    for (i_type = 1; i_type <= _e2; ++i_type) {
      { const int _e3 = nc_up;
      for (ic2 = 1; ic2 <= _e3; ++ic2) {
        ic = index_ic_up(ic2);
        mass_forc(ic) = (mass_forc(ic) + init_mass_up_t(ic2, i_type));
      } }
      calc_qss_forcing_init(n_points, n_points_super, nc_up, ptr(index_ic_up), ptr(dqsatdt_t), &init_mass_up_t(1, i_type), ptr(fields_par_up), &pert_tl_up_t(1, i_type), &pert_qt_up_t(1, i_type), ptr(grid_k), ptr(grid_kp1), ptr(fields_kp1), ptr(qss_forc));
    } }
  }
  if ((nc_dn > 0)) {
    { const int _e4 = n_dndraft_types;
    for (i_type = 1; i_type <= _e4; ++i_type) {
      { const int _e5 = nc_dn;
      for (ic2 = 1; ic2 <= _e5; ++ic2) {
        ic = index_ic_dn(ic2);
        mass_forc(ic) = (mass_forc(ic) + init_mass_dn_t(ic2, i_type));
      } }
      calc_qss_forcing_init(n_points, n_points_super, nc_dn, ptr(index_ic_dn), ptr(dqsatdt_t), &init_mass_dn_t(1, i_type), ptr(fields_par_dn), &pert_tl_dn_t(1, i_type), &pert_qt_dn_t(1, i_type), ptr(grid_k), ptr(grid_km1), ptr(fields_km1), ptr(qss_forc));
    } }
  }
  { const int _e6 = n_points;
  for (ic = 1; ic <= _e6; ++ic) {
    qss_forc(ic) = fmin2(qss_forc(ic), zero);
  } }
  { const int _e7 = n_points;
  for (ic = 1; ic <= _e7; ++ic) {
    imp_coef(ic) = (one / ((one + (((((mass_forc(ic) / fmax2(frac_r_k(ic), sqrt_min_float)) - (qss_forc(ic) / (((two * ((one + ((dqsatdt(ic) * l_con(ic)) / cp_tot(ic))))) * fmax2(q_cl_loc_k(ic), sqrt_min_float)))))) * comorph_timestep) / layer_mass_k(ic)))));
  } }
  { const int _e8 = nc_up;
  for (ic2 = 1; ic2 <= _e8; ++ic2) {
    ic = index_ic_up(ic2);
    { const int _e9 = n_updraft_types;
    for (i_type = 1; i_type <= _e9; ++i_type) {
      init_mass_up_t(ic2, i_type) = (init_mass_up_t(ic2, i_type) * imp_coef(ic));
    } }
  } }
  { const int _e10 = nc_dn;
  for (ic2 = 1; ic2 <= _e10; ++ic2) {
    ic = index_ic_dn(ic2);
    { const int _e11 = n_dndraft_types;
    for (i_type = 1; i_type <= _e11; ++i_type) {
      init_mass_dn_t(ic2, i_type) = (init_mass_dn_t(ic2, i_type) * imp_coef(ic));
    } }
  } }
  return;
}

}  // namespace lfric::physics::cm
