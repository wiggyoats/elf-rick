// microphysics_1 (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/microphysics_1.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/gen/activate_cond.hpp"
#include "science/physics_schemes/comorph/gen/ice_nucleation.hpp"
#include "science/physics_schemes/comorph/gen/calc_cond_properties.hpp"
#include "science/physics_schemes/comorph/gen/collision_ctl.hpp"

namespace lfric::physics::cm {

// microphysics_1 (microphysics_1.f90 lines 55-296)
void microphysics_1(int n_points, int n_points_super, int* nc_p, int* index_ic_p, float* ref_temp_p, float* qsat_liq_ref_p, float* dqsatdt_liq_p, float* delta_t_p, float* vert_len_p, float* rho_dry_p, float* rho_wet_p, float* cp_tot_p, float* temperature_p, float* q_vap_p, float* q_cond_p, float* q_loc_cond_p, float* wf_cond_p, float* kq_cond_p, float* kt_cond_p, float* dq_frz_cond_p, lg l_diags, moist_proc_diags_type& moist_proc_diags, int n_points_diag, int n_diags, float* diags_super_p) {
  using comorph_constants_mod::cond_params;
  using comorph_constants_mod::zero;
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::n_cond_species_liq;
  using comorph_constants_mod::n_cond_species_ice;
  V1<int> nc{nc_p, 1};
  V2<int> index_ic{index_ic_p, 1, (n_points), 1, (n_cond_species)};
  V1<float> ref_temp{ref_temp_p, 1};
  V1<float> qsat_liq_ref{qsat_liq_ref_p, 1};
  V1<float> dqsatdt_liq{dqsatdt_liq_p, 1};
  V1<float> delta_t{delta_t_p, 1};
  V1<float> vert_len{vert_len_p, 1};
  V1<float> rho_dry{rho_dry_p, 1};
  V1<float> rho_wet{rho_wet_p, 1};
  V1<float> cp_tot{cp_tot_p, 1};
  V1<float> temperature{temperature_p, 1};
  V1<float> q_vap{q_vap_p, 1};
  V2<float> q_cond{q_cond_p, 1, (n_points_super), 1, (n_cond_species)};
  V2<float> q_loc_cond{q_loc_cond_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> wf_cond{wf_cond_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> kq_cond{kq_cond_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> kt_cond{kt_cond_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> dq_frz_cond{dq_frz_cond_p, 1, (n_points), (n_cond_species_liq + 1), (n_cond_species) - ((n_cond_species_liq + 1)) + 1};
  V2<float> diags_super{diags_super_p, 1, (n_points_diag), 1, (n_diags)};
  [[maybe_unused]] A1<float> dt_over_lz(1, n_points);
  [[maybe_unused]] A2<float> n_cond(1, n_points, 1, n_cond_species);
  [[maybe_unused]] A2<float> r_cond(1, n_points, 1, n_cond_species);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_liq = uninit_value<int>();
  [[maybe_unused]] int i_ice = uninit_value<int>();
  [[maybe_unused]] int i_cond = uninit_value<int>();
  { const int _e1 = n_cond_species_liq;
  for (i_liq = 1; i_liq <= _e1; ++i_liq) {
    if ((cond_params(i_liq).pt->r_min > zero)) {
      activate_cond(n_points, nc(i_liq), &index_ic(1, i_liq), ptr(qsat_liq_ref), ptr(dqsatdt_liq), ptr(ref_temp), ptr(temperature), ptr(q_vap), &q_cond(1, i_liq));
    }
  } }
  if (([&]() { int _sum3 = -std::numeric_limits<int>::max(); for (int _i2 = 1; _i2 <= n_cond_species; ++_i2)  _sum3 = std::max<int>(_sum3, (nc(_i2))); return _sum3; }() > 0)) {
    { const int _e4 = n_cond_species;
    for (i_ice = (n_cond_species_liq + 1); i_ice <= _e4; ++i_ice) {
      { const int _e5 = n_points;
      for (ic = 1; ic <= _e5; ++ic) {
        dq_frz_cond(ic, i_ice) = zero;
      } }
    } }
    if ((n_cond_species_ice > 0)) {
      { const int _e6 = n_cond_species_liq;
      for (i_liq = 1; i_liq <= _e6; ++i_liq) {
        if ((nc(i_liq) > 0)) {
          i_ice = cond_params(i_liq).pt->i_cond_frzmlt;
          ice_nucleation(n_points, nc(i_liq), &index_ic(1, i_liq), nc(i_ice), &index_ic(1, i_ice), ptr(ref_temp), &q_cond(1, i_liq), &q_cond(1, i_ice), ptr(temperature), ptr(cp_tot), &dq_frz_cond(1, i_ice), l_diags, i_liq, i_ice, moist_proc_diags, n_points_diag, n_diags, ptr(diags_super));
        }
      } }
    }
    { const int _e7 = n_points;
    for (ic = 1; ic <= _e7; ++ic) {
      dt_over_lz(ic) = (delta_t(ic) / vert_len(ic));
    } }
    { const int _e8 = n_cond_species;
    for (i_cond = 1; i_cond <= _e8; ++i_cond) {
      calc_cond_properties_cmpr(n_points, nc(i_cond), &index_ic(1, i_cond), (*cond_params(i_cond).pt), ptr(ref_temp), &q_cond(1, i_cond), ptr(rho_dry), ptr(rho_wet), ptr(dt_over_lz), &q_loc_cond(1, i_cond), &n_cond(1, i_cond), &r_cond(1, i_cond), &wf_cond(1, i_cond), &kq_cond(1, i_cond), &kt_cond(1, i_cond));
    } }
    collision_ctl(n_points, n_points_super, ptr(nc), ptr(index_ic), ptr(q_loc_cond), ptr(n_cond), ptr(r_cond), ptr(wf_cond), ptr(delta_t), ptr(rho_dry), ptr(rho_wet), ptr(q_cond), ptr(cp_tot), ptr(temperature), ptr(dq_frz_cond), ptr(kq_cond), ptr(kt_cond), l_diags, moist_proc_diags, n_points_diag, n_diags, ptr(diags_super));
  }
  return;
}

}  // namespace lfric::physics::cm
