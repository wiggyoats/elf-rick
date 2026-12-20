// collision_ctl (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/collision_ctl.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/lat_heat_mod.hpp"
#include "science/physics_schemes/comorph/gen/collision_rate.hpp"
#include "science/physics_schemes/comorph/gen/lat_heat_mod.hpp"
#include "science/physics_schemes/comorph/gen/ice_rain_to_graupel.hpp"

namespace lfric::physics::cm {

// collision_ctl (collision_ctl.f90 lines 29-388)
void collision_ctl(int n_points, int n_points_super, int* nc_p, int* index_ic_p, float* q_loc_cond_p, float* n_cond_p, float* r_cond_p, float* wf_cond_p, float* delta_t_p, float* rho_dry_p, float* rho_wet_p, float* q_cond_p, float* cp_tot_p, float* temperature_p, float* dq_frz_cond_p, float* kq_cond_p, float* kt_cond_p, lg l_diags, moist_proc_diags_type& moist_proc_diags, int n_points_diag, int n_diags, float* diags_super_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::n_cond_species_liq;
  using comorph_constants_mod::cond_params;
  using comorph_constants_mod::l_cv_cf;
  using comorph_constants_mod::l_cv_graup;
  using comorph_constants_mod::i_cond_rain;
  using comorph_constants_mod::i_cond_cf;
  using comorph_constants_mod::i_cond_graup;
  using lat_heat_mod::i_phase_change_frz;
  V1<int> nc{nc_p, 1};
  V2<int> index_ic{index_ic_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> q_loc_cond{q_loc_cond_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> n_cond{n_cond_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> r_cond{r_cond_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> wf_cond{wf_cond_p, 1, (n_points), 1, (n_cond_species)};
  V1<float> delta_t{delta_t_p, 1};
  V1<float> rho_dry{rho_dry_p, 1};
  V1<float> rho_wet{rho_wet_p, 1};
  V2<float> q_cond{q_cond_p, 1, (n_points_super), 1, (n_cond_species)};
  V1<float> cp_tot{cp_tot_p, 1};
  V1<float> temperature{temperature_p, 1};
  V2<float> dq_frz_cond{dq_frz_cond_p, 1, (n_points), (n_cond_species_liq + 1), (n_cond_species) - ((n_cond_species_liq + 1)) + 1};
  V2<float> kq_cond{kq_cond_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> kt_cond{kt_cond_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> diags_super{diags_super_p, 1, (n_points_diag), 1, (n_diags)};
  [[maybe_unused]] A1<int> nc_col(1, n_cond_species);
  [[maybe_unused]] A2<int> index_ic_col(1, n_points, 1, n_cond_species);
  [[maybe_unused]] int nc_tmp = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic_tmp(1, n_points);
  [[maybe_unused]] A2<float> dq_col_cond(1, n_points, 1, n_cond_species);
  [[maybe_unused]] A1<float> factor(1, n_points);
  [[maybe_unused]] lg l_collect = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_cond = uninit_value<int>();
  [[maybe_unused]] int i_cond1 = uninit_value<int>();
  [[maybe_unused]] int i_cond2 = uninit_value<int>();
  [[maybe_unused]] int i_super = uninit_value<int>();
  if (l_diags) {
    { const int _e1 = n_cond_species;
    for (i_cond = 1; i_cond <= _e1; ++i_cond) {
      if ((nc(i_cond) > 0)) {
        if (moist_proc_diags.diags_cond(i_cond).pt->dq_col.flag) {
          throw std::runtime_error("collision_ctl: lines 163-169 not ported (not run in the BOMEX reference)");
        }
      }
    } }
  }
  { const int _e2 = n_cond_species_liq;
  for (i_cond1 = 1; i_cond1 <= _e2; ++i_cond1) {
    if ((nc(i_cond1) > 0)) {
      { const int _e3 = nc(i_cond1);
      for (ic2 = 1; ic2 <= _e3; ++ic2) {
        ic = index_ic(ic2, i_cond1);
        dq_col_cond(ic, i_cond1) = zero;
      } }
      l_collect = false;
      { const int _e4 = n_cond_species;
      for (i_cond2 = (i_cond1 + 1); i_cond2 <= _e4; ++i_cond2) {
        nc_col(i_cond2) = 0;
        if ((nc(i_cond2) > 0)) {
          if ((nc(i_cond1) == n_points)) {
            nc_col(i_cond2) = nc(i_cond2);
            for (int _i5 = 1; _i5 <= nc(i_cond2); ++_i5)
              index_ic_col(_i5, i_cond2) = index_ic(_i5, i_cond2);
          } else if ((nc(i_cond2) == n_points)) {
            nc_col(i_cond2) = nc(i_cond1);
            for (int _i6 = 1; _i6 <= nc(i_cond1); ++_i6)
              index_ic_col(_i6, i_cond2) = index_ic(_i6, i_cond1);
          } else {
            { const int _e7 = nc(i_cond2);
            for (ic2 = 1; ic2 <= _e7; ++ic2) {
              ic = index_ic(ic2, i_cond2);
              if ((q_cond(ic, i_cond1) > zero)) {
                nc_col(i_cond2) = (nc_col(i_cond2) + 1);
                index_ic_col(nc_col(i_cond2), i_cond2) = ic;
              }
            } }
          }
          if ((nc_col(i_cond2) > 0)) {
            collision_rate_cmpr(n_points, nc_col(i_cond2), &index_ic_col(1, i_cond2), &q_loc_cond(1, i_cond1), &n_cond(1, i_cond2), &r_cond(1, i_cond1), &r_cond(1, i_cond2), &wf_cond(1, i_cond1), &wf_cond(1, i_cond2), ptr(delta_t), ptr(rho_dry), ptr(rho_wet), cond_params(i_cond1).pt->rho, cond_params(i_cond2).pt->rho, cond_params(i_cond1).pt->area_coef, cond_params(i_cond2).pt->area_coef, &dq_col_cond(1, i_cond2));
            { const int _e8 = nc_col(i_cond2);
            for (ic2 = 1; ic2 <= _e8; ++ic2) {
              ic = index_ic_col(ic2, i_cond2);
              dq_col_cond(ic, i_cond1) = (dq_col_cond(ic, i_cond1) + dq_col_cond(ic, i_cond2));
            } }
            l_collect = true;
          }
        }
      } }
      if (l_collect) {
        nc_tmp = 0;
        { const int _e9 = nc(i_cond1);
        for (ic2 = 1; ic2 <= _e9; ++ic2) {
          ic = index_ic(ic2, i_cond1);
          if ((dq_col_cond(ic, i_cond1) > q_cond(ic, i_cond1))) {
            nc_tmp = (nc_tmp + 1);
            index_ic_tmp(nc_tmp) = ic;
          }
        } }
        if ((nc_tmp > 0)) {
          { const int _e10 = nc_tmp;
          for (ic2 = 1; ic2 <= _e10; ++ic2) {
            ic = index_ic_tmp(ic2);
            factor(ic) = (q_cond(ic, i_cond1) / dq_col_cond(ic, i_cond1));
            dq_col_cond(ic, i_cond1) = q_cond(ic, i_cond1);
          } }
          { const int _e11 = n_cond_species;
          for (i_cond2 = (i_cond1 + 1); i_cond2 <= _e11; ++i_cond2) {
            if ((nc_col(i_cond2) > 0)) {
              { const int _e12 = nc_tmp;
              for (ic2 = 1; ic2 <= _e12; ++ic2) {
                ic = index_ic_tmp(ic2);
                dq_col_cond(ic, i_cond2) = (dq_col_cond(ic, i_cond2) * factor(ic));
              } }
            }
          } }
        }
        { const int _e13 = nc(i_cond1);
        for (ic2 = 1; ic2 <= _e13; ++ic2) {
          ic = index_ic(ic2, i_cond1);
          q_cond(ic, i_cond1) = (q_cond(ic, i_cond1) - dq_col_cond(ic, i_cond1));
        } }
        { const int _e14 = n_cond_species;
        for (i_cond2 = (i_cond1 + 1); i_cond2 <= _e14; ++i_cond2) {
          if ((nc_col(i_cond2) > 0)) {
            { const int _e15 = nc_col(i_cond2);
            for (ic2 = 1; ic2 <= _e15; ++ic2) {
              ic = index_ic_col(ic2, i_cond2);
              q_cond(ic, i_cond2) = (q_cond(ic, i_cond2) + dq_col_cond(ic, i_cond2));
            } }
            if ((cond_params(i_cond2).pt->l_ice && ((!cond_params(i_cond1).pt->l_ice)))) {
              lat_heat_incr(n_points, nc_col(i_cond2), i_phase_change_frz, ptr(cp_tot), ptr(temperature), &index_ic_col(1, i_cond2), nullptr, &dq_col_cond(1, i_cond2));
              { const int _e16 = nc_col(i_cond2);
              for (ic2 = 1; ic2 <= _e16; ++ic2) {
                ic = index_ic_col(ic2, i_cond2);
                dq_frz_cond(ic, i_cond2) = (dq_frz_cond(ic, i_cond2) + dq_col_cond(ic, i_cond2));
              } }
            }
          }
        } }
        if ((((i_cond1 == i_cond_rain) && l_cv_cf) && l_cv_graup)) {
          if ((nc_col(i_cond_cf) > 0)) {
            ice_rain_to_graupel(n_points, nc_col(i_cond_cf), &index_ic_col(1, i_cond_cf), nc(i_cond_graup), &index_ic(1, i_cond_graup), &dq_col_cond(1, i_cond_cf), &dq_col_cond(1, i_cond1), &q_cond(1, i_cond1), &kq_cond(1, i_cond1), &kt_cond(1, i_cond1), &n_cond(1, i_cond_cf), &n_cond(1, i_cond1), &q_loc_cond(1, i_cond_cf), &q_loc_cond(1, i_cond1), &q_cond(1, i_cond_cf), &q_cond(1, i_cond_graup), &dq_frz_cond(1, i_cond_cf), &dq_frz_cond(1, i_cond_graup), &kq_cond(1, i_cond_graup), &kt_cond(1, i_cond_graup));
          }
        }
      }
    }
  } }
  if (l_diags) {
    { const int _e17 = n_cond_species;
    for (i_cond = 1; i_cond <= _e17; ++i_cond) {
      if ((nc(i_cond) > 0)) {
        if (moist_proc_diags.diags_cond(i_cond).pt->dq_col.flag) {
          throw std::runtime_error("collision_ctl: lines 373-380 not ported (not run in the BOMEX reference)");
        }
      }
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
