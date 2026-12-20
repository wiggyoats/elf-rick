// melt_ctl (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/melt_ctl.hpp"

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
#include "science/physics_schemes/comorph/gen/calc_cond_temp.hpp"
#include "science/physics_schemes/comorph/gen/toggle_melt.hpp"
#include "science/physics_schemes/comorph/gen/solve_tq.hpp"
#include "science/physics_schemes/comorph/gen/proc_incr.hpp"

namespace lfric::physics::cm {

// melt_ctl (melt_ctl.f90 lines 52-581)
void melt_ctl(int n_points, int* nc_p, int* index_ic_p, float* linear_qs_p, float* cp_tot_p, float* l_sub_p, float* l_fus_p, float* temperature_p, float* q_vap_p, float* kq_cond_p, float* kt_cond_p, float* coefs_melt_p, float* coefs_cond_p, float* coefs_cond_m_p, float* dq_melt_p, lg* l_melt_p, float* coefs_temp_p, float* coefs_q_vap_p, float* imp_temp_p, float* imp_q_vap_p, int* nc_in_p, int* index_ic_in_p, lg* l_trunc_mlt_p) {
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::n_cond_species_liq;
  using comorph_constants_mod::n_cond_species_ice;
  using comorph_constants_mod::melt_check_temp;
  using comorph_constants_mod::melt_temp;
  using comorph_constants_mod::zero;
  using comorph_constants_mod::indi_thresh;
  using comorph_constants_mod::cond_params;
  using linear_qs_mod::n_linear_qs_fields;
  using linear_qs_mod::i_ref_temp;
  using linear_qs_mod::i_qsat_liq_ref;
  using linear_qs_mod::i_qsat_ice_ref;
  using linear_qs_mod::i_dqsatdt_ice;
  using phase_change_coefs_mod::n_coefs;
  V1<int> nc{nc_p, 1};
  V2<int> index_ic{index_ic_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> linear_qs{linear_qs_p, 1, (n_points), 1, (n_linear_qs_fields)};
  V1<float> cp_tot{cp_tot_p, 1};
  V1<float> l_sub{l_sub_p, 1};
  V1<float> l_fus{l_fus_p, 1};
  V1<float> temperature{temperature_p, 1};
  V1<float> q_vap{q_vap_p, 1};
  V2<float> kq_cond{kq_cond_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> kt_cond{kt_cond_p, 1, (n_points), 1, (n_cond_species)};
  V3<float> coefs_melt{coefs_melt_p, 1, (n_points), 1, (n_coefs), (n_cond_species_liq + 1), (n_cond_species) - ((n_cond_species_liq + 1)) + 1};
  V3<float> coefs_cond{coefs_cond_p, 1, (n_points), 1, (n_coefs), 1, (n_cond_species)};
  V3<float> coefs_cond_m{coefs_cond_m_p, 1, (n_points), 1, (n_coefs), (n_cond_species_liq + 1), (n_cond_species) - ((n_cond_species_liq + 1)) + 1};
  V2<float> dq_melt{dq_melt_p, 1, (n_points), (n_cond_species_liq + 1), (n_cond_species) - ((n_cond_species_liq + 1)) + 1};
  V2<lg> l_melt{l_melt_p, 1, (n_points), (n_cond_species_liq + 1), (n_cond_species) - ((n_cond_species_liq + 1)) + 1};
  V2<float> coefs_temp{coefs_temp_p, 1, (n_points), 1, (n_coefs)};
  V2<float> coefs_q_vap{coefs_q_vap_p, 1, (n_points), 1, (n_coefs)};
  V1<float> imp_temp{imp_temp_p, 1};
  V1<float> imp_q_vap{imp_q_vap_p, 1};
  V1<int> index_ic_in{index_ic_in_p, 1};
  V2<lg> l_trunc_mlt{l_trunc_mlt_p, 1, (n_points), (n_cond_species_liq + 1), (n_cond_species) - ((n_cond_species_liq + 1)) + 1};
  const lg l_ice = true;
  const lg l_full_do_false = false;
  [[maybe_unused]] A1<int> nc_check((n_cond_species_liq + 1), n_cond_species);
  [[maybe_unused]] A2<int> index_ic_check(1, n_points, (n_cond_species_liq + 1), n_cond_species);
  [[maybe_unused]] int nc_cor = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic_cor(1, n_points);
  [[maybe_unused]] int nc_tmp = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic_tmp(1, n_points);
  [[maybe_unused]] A1<lg> l_full_do((n_cond_species_liq + 1), n_cond_species);
  [[maybe_unused]] A1<lg> l_checked(1, n_points);
  [[maybe_unused]] A1<lg> l_check_again(1, n_points);
  [[maybe_unused]] A1<float> cond_temp(1, n_points);
  [[maybe_unused]] lg l_switch_on = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_ice = uninit_value<int>();
  [[maybe_unused]] int i_ice2 = uninit_value<int>();
  [[maybe_unused]] int iter = uninit_value<int>();
  [[maybe_unused]] int i_liq_mlt = uninit_value<int>();
  if ((index_ic_in_p != nullptr)) {
    for (int _i1 = (n_cond_species_liq + 1); _i1 <= n_cond_species; ++_i1)
      nc_check(_i1) = 0;
    { const int _e2 = (*nc_in_p);
    for (ic2 = 1; ic2 <= _e2; ++ic2) {
      ic = index_ic_in(ic2);
      if ((linear_qs(ic, i_ref_temp) > melt_check_temp)) {
        { const int _e3 = n_cond_species;
        for (i_ice = (n_cond_species_liq + 1); i_ice <= _e3; ++i_ice) {
          if ((kq_cond(ic, i_ice) > zero)) {
            if ((!l_melt(ic, i_ice))) {
              nc_check(i_ice) = (nc_check(i_ice) + 1);
              index_ic_check(nc_check(i_ice), i_ice) = ic;
            }
          }
        } }
      }
    } }
    { const int _e4 = (*nc_in_p);
    for (ic2 = 1; ic2 <= _e4; ++ic2) {
      ic = index_ic_in(ic2);
      l_check_again(ic) = false;
    } }
    { const int _e5 = n_cond_species;
    for (i_ice = (n_cond_species_liq + 1); i_ice <= _e5; ++i_ice) {
      l_full_do(i_ice) = false;
    } }
  } else {
    { const int _e6 = n_cond_species;
    for (i_ice = (n_cond_species_liq + 1); i_ice <= _e6; ++i_ice) {
      nc_check(i_ice) = 0;
      { const int _e7 = nc(i_ice);
      for (ic2 = 1; ic2 <= _e7; ++ic2) {
        ic = index_ic(ic2, i_ice);
        if ((linear_qs(ic, i_ref_temp) > melt_check_temp)) {
          nc_check(i_ice) = (nc_check(i_ice) + 1);
          index_ic_check(nc_check(i_ice), i_ice) = ic;
        }
      } }
    } }
    { const int _e8 = n_points;
    for (ic = 1; ic <= _e8; ++ic) {
      l_check_again(ic) = false;
    } }
    { const int _e9 = n_cond_species;
    for (i_ice = (n_cond_species_liq + 1); i_ice <= _e9; ++i_ice) {
      l_full_do(i_ice) = (static_cast<float>(nc_check(i_ice)) > (indi_thresh * static_cast<float>(n_points)));
    } }
  }
  { const int _e10 = n_cond_species;
  for (i_ice = (n_cond_species_liq + 1); i_ice <= _e10; ++i_ice) {
    if ((nc_check(i_ice) > 0)) {
      calc_cond_temp(n_points, nc_check(i_ice), &index_ic_check(1, i_ice), l_full_do(i_ice), l_ice, &linear_qs(1, i_qsat_liq_ref), &linear_qs(1, i_qsat_ice_ref), &linear_qs(1, i_dqsatdt_ice), &kq_cond(1, i_ice), ptr(imp_temp), ptr(imp_q_vap), &coefs_cond(1, 1, i_ice), ptr(cond_temp));
      { const int _e11 = nc_check(i_ice);
      for (ic2 = 1; ic2 <= _e11; ++ic2) {
        ic = index_ic_check(ic2, i_ice);
        l_check_again(ic) = (l_check_again(ic) || ((cond_temp(ic) + linear_qs(ic, i_ref_temp)) > melt_temp));
      } }
    }
  } }
  { const int _e12 = n_cond_species;
  for (i_ice = (n_cond_species_liq + 1); i_ice <= _e12; ++i_ice) {
    if ((nc_check(i_ice) > 0)) {
      nc_tmp = nc_check(i_ice);
      nc_check(i_ice) = 0;
      { const int _e13 = nc_tmp;
      for (ic2 = 1; ic2 <= _e13; ++ic2) {
        ic = index_ic_check(ic2, i_ice);
        if (l_check_again(ic)) {
          nc_check(i_ice) = (nc_check(i_ice) + 1);
          index_ic_check(nc_check(i_ice), i_ice) = ic;
        }
      } }
      if ((nc_check(i_ice) > 0)) {
        if ((!(index_ic_in_p != nullptr))) {
          l_full_do(i_ice) = (static_cast<float>(nc_check(i_ice)) > (indi_thresh * static_cast<float>(n_points)));
        }
        i_liq_mlt = cond_params(i_ice).pt->i_cond_frzmlt;
        l_switch_on = true;
        toggle_melt(n_points, nc_check(i_ice), &index_ic_check(1, i_ice), l_switch_on, ptr(l_sub), ptr(l_fus), ptr(cp_tot), &coefs_melt(1, 1, i_ice), &coefs_cond(1, 1, i_ice), &coefs_cond_m(1, 1, i_ice), ptr(coefs_temp), ptr(coefs_q_vap), &l_melt(1, i_ice), &coefs_cond(1, 1, i_liq_mlt), i_ice, l_trunc_mlt_p);
        solve_tq(n_points, l_full_do(i_ice), &linear_qs(1, i_ref_temp), &linear_qs(1, i_qsat_liq_ref), ptr(coefs_temp), ptr(coefs_q_vap), ptr(temperature), ptr(q_vap), ptr(imp_temp), ptr(imp_q_vap), ptr(kq_cond), ptr(kt_cond), ptr(coefs_cond), ptr(coefs_cond_m), ptr(coefs_melt), &nc_check(i_ice), &index_ic_check(1, i_ice));
      }
    }
  } }
  if ((index_ic_in_p != nullptr)) {
    { const int _e14 = n_cond_species;
    for (i_ice = (n_cond_species_liq + 1); i_ice <= _e14; ++i_ice) {
      nc_check(i_ice) = 0;
      { const int _e15 = (*nc_in_p);
      for (ic2 = 1; ic2 <= _e15; ++ic2) {
        ic = index_ic_in(ic2);
        if (l_melt(ic, i_ice)) {
          nc_check(i_ice) = (nc_check(i_ice) + 1);
          index_ic_check(nc_check(i_ice), i_ice) = ic;
        }
      } }
    } }
  }
  { const int _e16 = n_cond_species;
  for (i_ice = (n_cond_species_liq + 1); i_ice <= _e16; ++i_ice) {
    if ((nc_check(i_ice) > 0)) {
      proc_incr(n_points, nc_check(i_ice), &index_ic_check(1, i_ice), l_full_do_false, ptr(imp_temp), ptr(imp_q_vap), &coefs_melt(1, 1, i_ice), &dq_melt(1, i_ice));
    }
  } }
  iter = 0;
  { while ((([&]() { int _sum18 = -std::numeric_limits<int>::max(); for (int _i17 = (n_cond_species_liq + 1); _i17 <= n_cond_species; ++_i17)  _sum18 = std::max<int>(_sum18, (nc_check(_i17))); return _sum18; }() > 0) && (iter < n_cond_species_ice))) {
    iter = (iter + 1);
    { const int _e19 = n_cond_species;
    for (i_ice = (n_cond_species_liq + 1); i_ice <= _e19; ++i_ice) {
      if ((nc_check(i_ice) > 0)) {
        { const int _e20 = nc_check(i_ice);
        for (ic2 = 1; ic2 <= _e20; ++ic2) {
          ic = index_ic_check(ic2, i_ice);
          l_checked(ic) = false;
          l_check_again(ic) = false;
        } }
      }
    } }
    { const int _e21 = n_cond_species;
    for (i_ice = (n_cond_species_liq + 1); i_ice <= _e21; ++i_ice) {
      if ((nc_check(i_ice) > 0)) {
        nc_cor = 0;
        { const int _e22 = nc_check(i_ice);
        for (ic2 = 1; ic2 <= _e22; ++ic2) {
          ic = index_ic_check(ic2, i_ice);
          if ((dq_melt(ic, i_ice) < zero)) {
            nc_cor = (nc_cor + 1);
            index_ic_cor(nc_cor) = ic;
          }
        } }
        if ((nc_cor > 0)) {
          // set check-again at corrected points already checked for an earlier species
          for (ic2 = 1; ic2 <= nc_cor; ++ic2) {
            ic = index_ic_cor(ic2);
            l_check_again(ic) = (l_check_again(ic) || l_checked(ic));
          }
          // turn melting off at these points (into the liquid species this ice melts into)
          i_liq_mlt = cond_params(i_ice).pt->i_cond_frzmlt;
          l_switch_on = false;
          toggle_melt(n_points, nc_cor, &index_ic_cor(1), l_switch_on, ptr(l_sub), ptr(l_fus), ptr(cp_tot), &coefs_melt(1, 1, i_ice), &coefs_cond(1, 1, i_ice), &coefs_cond_m(1, 1, i_ice), ptr(coefs_temp), ptr(coefs_q_vap), &l_melt(1, i_ice), &coefs_cond(1, 1, i_liq_mlt), i_ice, l_trunc_mlt_p);
          // the implicit T, q solve again with the modified coefficients
          solve_tq(n_points, l_full_do_false, &linear_qs(1, i_ref_temp), &linear_qs(1, i_qsat_liq_ref), ptr(coefs_temp), ptr(coefs_q_vap), ptr(temperature), ptr(q_vap), ptr(imp_temp), ptr(imp_q_vap), ptr(kq_cond), ptr(kt_cond), ptr(coefs_cond), ptr(coefs_cond_m), ptr(coefs_melt), &nc_cor, &index_ic_cor(1));
          for (ic2 = 1; ic2 <= nc_cor; ++ic2) {
            ic = index_ic_cor(ic2);
            dq_melt(ic, i_ice) = zero;
          }
          // the other species' melting rates, consistent with the new implicit solution
          for (i_ice2 = (n_cond_species_liq + 1); i_ice2 <= n_cond_species; ++i_ice2) {
            if (!(i_ice2 == i_ice)) {
              nc_tmp = 0;
              for (ic2 = 1; ic2 <= nc_cor; ++ic2) {
                ic = index_ic_cor(ic2);
                if (l_melt(ic, i_ice2)) {
                  nc_tmp = (nc_tmp + 1);
                  index_ic_tmp(nc_tmp) = ic;
                }
              }
              if ((nc_tmp > 0)) {
                proc_incr(n_points, nc_tmp, &index_ic_tmp(1), l_full_do_false, ptr(imp_temp), ptr(imp_q_vap), &coefs_melt(1, 1, i_ice2), &dq_melt(1, i_ice2));
              }
            }
          }
        }
        { const int _e23 = nc_check(i_ice);
        for (ic2 = 1; ic2 <= _e23; ++ic2) {
          ic = index_ic_check(ic2, i_ice);
          l_checked(ic) = true;
        } }
      }
    } }
    { const int _e24 = n_cond_species;
    for (i_ice = (n_cond_species_liq + 1); i_ice <= _e24; ++i_ice) {
      if ((nc_check(i_ice) > 0)) {
        nc_tmp = nc_check(i_ice);
        nc_check(i_ice) = 0;
        { const int _e25 = nc_tmp;
        for (ic2 = 1; ic2 <= _e25; ++ic2) {
          ic = index_ic_check(ic2, i_ice);
          if (l_check_again(ic)) {
            nc_check(i_ice) = (nc_check(i_ice) + 1);
            index_ic_check(nc_check(i_ice), i_ice) = ic;
          }
        } }
      }
    } }
  } }
  return;
}

}  // namespace lfric::physics::cm
