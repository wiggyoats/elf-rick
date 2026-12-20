// check_negatives (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/check_negatives.hpp"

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
#include "science/physics_schemes/comorph/gen/modify_coefs_ice.hpp"
#include "science/physics_schemes/comorph/gen/solve_tq.hpp"
#include "science/physics_schemes/comorph/gen/melt_ctl.hpp"
#include "science/physics_schemes/comorph/gen/proc_incr.hpp"
#include "science/physics_schemes/comorph/gen/modify_coefs_liq.hpp"

namespace lfric::physics::cm {

// check_negatives (check_negatives.f90 lines 37-477)
void check_negatives(int n_points, int n_points_super, int* nc_p, int* index_ic_p, float* linear_qs_p, float* cp_tot_p, float* l_con_p, float* l_sub_p, float* l_fus_p, float* temperature_p, float* q_vap_p, float* q_cond_p, float* kq_cond_p, float* kt_cond_p, float* coefs_melt_p, float* coefs_cond_p, float* coefs_cond_m_p, float* dq_cond_p, float* dq_melt_p, lg* l_melt_p, float* coefs_temp_p, float* coefs_q_vap_p, float* imp_temp_p, float* imp_q_vap_p) {
  using comorph_constants_mod::cond_params;
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::n_cond_species_liq;
  using comorph_constants_mod::n_cond_species_ice;
  using comorph_constants_mod::zero;
  using linear_qs_mod::n_linear_qs_fields;
  using linear_qs_mod::i_ref_temp;
  using linear_qs_mod::i_qsat_liq_ref;
  using phase_change_coefs_mod::n_coefs;
  V1<int> nc{nc_p, 1};
  V2<int> index_ic{index_ic_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> linear_qs{linear_qs_p, 1, (n_points), 1, (n_linear_qs_fields)};
  V1<float> cp_tot{cp_tot_p, 1};
  V1<float> l_con{l_con_p, 1};
  V1<float> l_sub{l_sub_p, 1};
  V1<float> l_fus{l_fus_p, 1};
  V1<float> temperature{temperature_p, 1};
  V1<float> q_vap{q_vap_p, 1};
  V2<float> q_cond{q_cond_p, 1, (n_points_super), 1, (n_cond_species)};
  V2<float> kq_cond{kq_cond_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> kt_cond{kt_cond_p, 1, (n_points), 1, (n_cond_species)};
  V3<float> coefs_melt{coefs_melt_p, 1, (n_points), 1, (n_coefs), (n_cond_species_liq + 1), (n_cond_species) - ((n_cond_species_liq + 1)) + 1};
  V3<float> coefs_cond{coefs_cond_p, 1, (n_points), 1, (n_coefs), 1, (n_cond_species)};
  V3<float> coefs_cond_m{coefs_cond_m_p, 1, (n_points), 1, (n_coefs), (n_cond_species_liq + 1), (n_cond_species) - ((n_cond_species_liq + 1)) + 1};
  V2<float> dq_cond{dq_cond_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> dq_melt{dq_melt_p, 1, (n_points), (n_cond_species_liq + 1), (n_cond_species) - ((n_cond_species_liq + 1)) + 1};
  V2<lg> l_melt{l_melt_p, 1, (n_points), (n_cond_species_liq + 1), (n_cond_species) - ((n_cond_species_liq + 1)) + 1};
  V2<float> coefs_temp{coefs_temp_p, 1, (n_points), 1, (n_coefs)};
  V2<float> coefs_q_vap{coefs_q_vap_p, 1, (n_points), 1, (n_coefs)};
  V1<float> imp_temp{imp_temp_p, 1};
  V1<float> imp_q_vap{imp_q_vap_p, 1};
  const lg l_full_do_false = false;
  [[maybe_unused]] A1<int> nc_check(1, n_cond_species);
  [[maybe_unused]] A2<int> index_ic_check(1, n_points, 1, n_cond_species);
  [[maybe_unused]] int nc_cor = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic_cor(1, n_points);
  [[maybe_unused]] A1<lg> l_checked(1, n_points);
  [[maybe_unused]] A1<lg> l_check_again(1, n_points);
  [[maybe_unused]] A2<lg> l_trunc_mlt(1, n_points, (n_cond_species_liq + 1), n_cond_species);
  [[maybe_unused]] A1<float> melt_source(1, n_points);
  [[maybe_unused]] lg l_any_melt = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_cond = uninit_value<int>();
  [[maybe_unused]] int i_liq = uninit_value<int>();
  [[maybe_unused]] int i_ice = uninit_value<int>();
  [[maybe_unused]] int iter = uninit_value<int>();
  { const int _e1 = n_cond_species;
  for (i_cond = 1; i_cond <= _e1; ++i_cond) {
    nc_check(i_cond) = nc(i_cond);
    for (int _i2 = 1; _i2 <= nc(i_cond); ++_i2)
      index_ic_check(_i2, i_cond) = index_ic(_i2, i_cond);
  } }
  { const int _e3 = n_cond_species;
  for (i_cond = (n_cond_species_liq + 1); i_cond <= _e3; ++i_cond) {
    if ((nc(i_cond) > 0)) {
      { const int _e4 = nc(i_cond);
      for (ic2 = 1; ic2 <= _e4; ++ic2) {
        l_trunc_mlt(index_ic(ic2, i_cond), i_cond) = false;
      } }
    }
  } }
  iter = 0;
  { while ((([&]() { int _sum6 = -std::numeric_limits<int>::max(); for (int _i5 = 1; _i5 <= n_cond_species; ++_i5)  _sum6 = std::max<int>(_sum6, (nc_check(_i5))); return _sum6; }() > 0) && (iter < n_cond_species))) {
    iter = (iter + 1);
    { const int _e7 = n_cond_species;
    for (i_cond = 1; i_cond <= _e7; ++i_cond) {
      if ((nc_check(i_cond) > 0)) {
        { const int _e8 = nc_check(i_cond);
        for (ic2 = 1; ic2 <= _e8; ++ic2) {
          ic = index_ic_check(ic2, i_cond);
          l_checked(ic) = false;
          l_check_again(ic) = false;
        } }
      }
    } }
    if ((n_cond_species_ice > 0)) {
      { const int _e9 = n_cond_species;
      for (i_ice = (n_cond_species_liq + 1); i_ice <= _e9; ++i_ice) {
        if ((nc_check(i_ice) > 0)) {
          nc_cor = 0;
          { const int _e10 = nc_check(i_ice);
          for (ic2 = 1; ic2 <= _e10; ++ic2) {
            ic = index_ic_check(ic2, i_ice);
            if (((q_cond(ic, i_ice) + ((dq_cond(ic, i_ice) - dq_melt(ic, i_ice)))) < zero)) {
              nc_cor = (nc_cor + 1);
              index_ic_cor(nc_cor) = ic;
            }
          } }
          if ((nc_cor > 0)) {
            { const int _e11 = nc_cor;
            for (ic2 = 1; ic2 <= _e11; ++ic2) {
              ic = index_ic_cor(ic2);
              l_check_again(ic) = (l_check_again(ic) || l_checked(ic));
            } }
            modify_coefs_ice(n_points, nc_cor, ptr(index_ic_cor), ptr(l_sub), ptr(l_fus), ptr(cp_tot), &q_cond(1, i_ice), &dq_cond(1, i_ice), &dq_melt(1, i_ice), &l_melt(1, i_ice), &coefs_cond(1, 1, i_ice), &coefs_melt(1, 1, i_ice), &coefs_cond_m(1, 1, i_ice), ptr(coefs_temp), ptr(coefs_q_vap));
            solve_tq(n_points, l_full_do_false, &linear_qs(1, i_ref_temp), &linear_qs(1, i_qsat_liq_ref), ptr(coefs_temp), ptr(coefs_q_vap), ptr(temperature), ptr(q_vap), ptr(imp_temp), ptr(imp_q_vap), ptr(kq_cond), ptr(kt_cond), ptr(coefs_cond), ptr(coefs_cond_m), ptr(coefs_melt), &nc_cor, ptr(index_ic_cor));
            melt_ctl(n_points, ptr(nc_check), ptr(index_ic_check), ptr(linear_qs), ptr(cp_tot), ptr(l_sub), ptr(l_fus), ptr(temperature), ptr(q_vap), ptr(kq_cond), ptr(kt_cond), ptr(coefs_melt), ptr(coefs_cond), ptr(coefs_cond_m), ptr(dq_melt), ptr(l_melt), ptr(coefs_temp), ptr(coefs_q_vap), ptr(imp_temp), ptr(imp_q_vap), &nc_cor, ptr(index_ic_cor), ptr(l_trunc_mlt));
            { const int _e12 = n_cond_species;
            for (i_cond = 1; i_cond <= _e12; ++i_cond) {
              proc_incr(n_points, nc_cor, ptr(index_ic_cor), l_full_do_false, ptr(imp_temp), ptr(imp_q_vap), &coefs_cond(1, 1, i_cond), &dq_cond(1, i_cond));
            } }
          }
          { const int _e13 = nc_check(i_ice);
          for (ic2 = 1; ic2 <= _e13; ++ic2) {
            ic = index_ic_check(ic2, i_ice);
            l_checked(ic) = true;
          } }
        }
      } }
    }
    { const int _e14 = n_cond_species_liq;
    for (i_liq = 1; i_liq <= _e14; ++i_liq) {
      if ((nc_check(i_liq) > 0)) {
        { const int _e15 = nc_check(i_liq);
        for (ic2 = 1; ic2 <= _e15; ++ic2) {
          melt_source(ic2) = zero;
        } }
        l_any_melt = false;
        if ((n_cond_species_ice > 0)) {
          { const int _e16 = n_cond_species;
          for (i_ice = (n_cond_species_liq + 1); i_ice <= _e16; ++i_ice) {
            if ((cond_params(i_ice).pt->i_cond_frzmlt == i_liq)) {
              if ((nc(i_ice) > 0)) {
                l_any_melt = true;
                { const int _e17 = nc_check(i_liq);
                for (ic2 = 1; ic2 <= _e17; ++ic2) {
                  ic = index_ic_check(ic2, i_liq);
                  melt_source(ic2) = (melt_source(ic2) + dq_melt(ic, i_ice));
                } }
              }
            }
          } }
        }
        nc_cor = 0;
        { const int _e18 = nc_check(i_liq);
        for (ic2 = 1; ic2 <= _e18; ++ic2) {
          ic = index_ic_check(ic2, i_liq);
          if (((q_cond(ic, i_liq) + ((dq_cond(ic, i_liq) + melt_source(ic2)))) < zero)) {
            nc_cor = (nc_cor + 1);
            index_ic_cor(nc_cor) = ic;
          }
        } }
        if ((nc_cor > 0)) {
          { const int _e19 = nc_cor;
          for (ic2 = 1; ic2 <= _e19; ++ic2) {
            ic = index_ic_cor(ic2);
            l_check_again(ic) = (l_check_again(ic) || l_checked(ic));
          } }
          modify_coefs_liq(n_points, nc_cor, ptr(index_ic_cor), l_any_melt, i_liq, ptr(l_con), ptr(cp_tot), &q_cond(1, i_liq), ptr(l_melt), ptr(l_trunc_mlt), ptr(coefs_melt), &coefs_cond(1, 1, i_liq), ptr(coefs_temp), ptr(coefs_q_vap));
          solve_tq(n_points, l_full_do_false, &linear_qs(1, i_ref_temp), &linear_qs(1, i_qsat_liq_ref), ptr(coefs_temp), ptr(coefs_q_vap), ptr(temperature), ptr(q_vap), ptr(imp_temp), ptr(imp_q_vap), ptr(kq_cond), ptr(kt_cond), ptr(coefs_cond), ptr(coefs_cond_m), ptr(coefs_melt), &nc_cor, ptr(index_ic_cor));
          if ((n_cond_species_ice > 0)) {
            if (([&]() { int _sum21 = -std::numeric_limits<int>::max(); for (int _i20 = (n_cond_species_liq + 1); _i20 <= n_cond_species; ++_i20)  _sum21 = std::max<int>(_sum21, (nc_check(_i20))); return _sum21; }() > 0)) {
              melt_ctl(n_points, ptr(nc_check), ptr(index_ic_check), ptr(linear_qs), ptr(cp_tot), ptr(l_sub), ptr(l_fus), ptr(temperature), ptr(q_vap), ptr(kq_cond), ptr(kt_cond), ptr(coefs_melt), ptr(coefs_cond), ptr(coefs_cond_m), ptr(dq_melt), ptr(l_melt), ptr(coefs_temp), ptr(coefs_q_vap), ptr(imp_temp), ptr(imp_q_vap), &nc_cor, ptr(index_ic_cor), ptr(l_trunc_mlt));
            }
          }
          { const int _e22 = n_cond_species;
          for (i_cond = 1; i_cond <= _e22; ++i_cond) {
            proc_incr(n_points, nc_cor, ptr(index_ic_cor), l_full_do_false, ptr(imp_temp), ptr(imp_q_vap), &coefs_cond(1, 1, i_cond), &dq_cond(1, i_cond));
          } }
        }
        { const int _e23 = nc_check(i_liq);
        for (ic2 = 1; ic2 <= _e23; ++ic2) {
          ic = index_ic_check(ic2, i_liq);
          l_checked(ic) = true;
        } }
      }
    } }
    { const int _e24 = n_cond_species;
    for (i_cond = 1; i_cond <= _e24; ++i_cond) {
      if ((nc_check(i_cond) > 0)) {
        nc_cor = nc_check(i_cond);
        nc_check(i_cond) = 0;
        { const int _e25 = nc_cor;
        for (ic2 = 1; ic2 <= _e25; ++ic2) {
          ic = index_ic_check(ic2, i_cond);
          if (l_check_again(ic)) {
            nc_check(i_cond) = (nc_check(i_cond) + 1);
            index_ic_check(nc_check(i_cond), i_cond) = ic;
          }
        } }
      }
    } }
  } }
  return;
}

}  // namespace lfric::physics::cm
