// calc_phase_change_coefs (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_phase_change_coefs.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/phase_change_coefs_mod.hpp"

namespace lfric::physics::cm {

// calc_phase_change_coefs (calc_phase_change_coefs.f90 lines 33-487)
void calc_phase_change_coefs(int n_points, int* nc_p, int* index_ic_p, lg* l_full_do_p, float* ref_temp_p, float* qsat_liq_ref_p, float* qsat_ice_ref_p, float* dqsatdt_liq_p, float* dqsatdt_ice_p, float* l_con_p, float* l_sub_p, float* l_fus_p, float* cp_tot_p, float* delta_t_p, float* delta_z_p, float* wind_w_p, float* prev_temp_p, float* kq_cond_p, float* kt_cond_p, float* wf_cond_p, float* q_loc_cond_p, float* dq_frz_cond_p, float* q_vap_p, float* coefs_cond_p, float* coefs_melt_p, float* coefs_cond_m_p, float* coefs_temp_p, float* coefs_q_vap_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::n_cond_species_liq;
  using comorph_constants_mod::one;
  using comorph_constants_mod::cp_dry;
  using comorph_constants_mod::cp_vap;
  using comorph_constants_mod::cp_liq;
  using comorph_constants_mod::cp_ice;
  using comorph_constants_mod::melt_temp;
  using comorph_constants_mod::sqrt_min_float;
  using phase_change_coefs_mod::n_coefs;
  using phase_change_coefs_mod::i_q;
  using phase_change_coefs_mod::i_t;
  using phase_change_coefs_mod::i_0;
  V1<int> nc{nc_p, 1};
  V2<int> index_ic{index_ic_p, 1, (n_points), 1, (n_cond_species)};
  V1<lg> l_full_do{l_full_do_p, 1};
  V1<float> ref_temp{ref_temp_p, 1};
  V1<float> qsat_liq_ref{qsat_liq_ref_p, 1};
  V1<float> qsat_ice_ref{qsat_ice_ref_p, 1};
  V1<float> dqsatdt_liq{dqsatdt_liq_p, 1};
  V1<float> dqsatdt_ice{dqsatdt_ice_p, 1};
  V1<float> l_con{l_con_p, 1};
  V1<float> l_sub{l_sub_p, 1};
  V1<float> l_fus{l_fus_p, 1};
  V1<float> cp_tot{cp_tot_p, 1};
  V1<float> delta_t{delta_t_p, 1};
  V1<float> delta_z{delta_z_p, 1};
  V1<float> wind_w{wind_w_p, 1};
  V1<float> prev_temp{prev_temp_p, 1};
  V2<float> kq_cond{kq_cond_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> kt_cond{kt_cond_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> wf_cond{wf_cond_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> q_loc_cond{q_loc_cond_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> dq_frz_cond{dq_frz_cond_p, 1, (n_points), (n_cond_species_liq + 1), (n_cond_species) - ((n_cond_species_liq + 1)) + 1};
  V1<float> q_vap{q_vap_p, 1};
  V3<float> coefs_cond{coefs_cond_p, 1, (n_points), 1, (n_coefs), 1, (n_cond_species)};
  V3<float> coefs_melt{coefs_melt_p, 1, (n_points), 1, (n_coefs), (n_cond_species_liq + 1), (n_cond_species) - ((n_cond_species_liq + 1)) + 1};
  V3<float> coefs_cond_m{coefs_cond_m_p, 1, (n_points), 1, (n_coefs), (n_cond_species_liq + 1), (n_cond_species) - ((n_cond_species_liq + 1)) + 1};
  V2<float> coefs_temp{coefs_temp_p, 1, (n_points), 1, (n_coefs)};
  V2<float> coefs_q_vap{coefs_q_vap_p, 1, (n_points), 1, (n_coefs)};
  [[maybe_unused]] A1<float> lrcp(1, n_points);
  [[maybe_unused]] A1<float> kt_cp(1, n_points);
  [[maybe_unused]] A1<float> fall_term(1, n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_liq = uninit_value<int>();
  [[maybe_unused]] int i_ice = uninit_value<int>();
  [[maybe_unused]] int i_cond = uninit_value<int>();
  [[maybe_unused]] int i_coef = uninit_value<int>();
  { const int _e1 = n_cond_species;
  for (i_cond = 1; i_cond <= _e1; ++i_cond) {
    { const int _e2 = n_coefs;
    for (i_coef = 1; i_coef <= _e2; ++i_coef) {
      { const int _e3 = n_points;
      for (ic = 1; ic <= _e3; ++ic) {
        coefs_cond(ic, i_coef, i_cond) = zero;
      } }
    } }
  } }
  { const int _e4 = n_cond_species;
  for (i_ice = (n_cond_species_liq + 1); i_ice <= _e4; ++i_ice) {
    { const int _e5 = n_coefs;
    for (i_coef = 1; i_coef <= _e5; ++i_coef) {
      { const int _e6 = n_points;
      for (ic = 1; ic <= _e6; ++ic) {
        coefs_melt(ic, i_coef, i_ice) = zero;
      } }
    } }
  } }
  { const int _e7 = n_cond_species;
  for (i_ice = (n_cond_species_liq + 1); i_ice <= _e7; ++i_ice) {
    { const int _e8 = n_coefs;
    for (i_coef = 1; i_coef <= _e8; ++i_coef) {
      { const int _e9 = n_points;
      for (ic = 1; ic <= _e9; ++ic) {
        coefs_cond_m(ic, i_coef, i_ice) = zero;
      } }
    } }
  } }
  { const int _e10 = n_coefs;
  for (i_coef = 1; i_coef <= _e10; ++i_coef) {
    { const int _e11 = n_points;
    for (ic = 1; ic <= _e11; ++ic) {
      coefs_temp(ic, i_coef) = zero;
    } }
  } }
  { const int _e12 = n_coefs;
  for (i_coef = 1; i_coef <= _e12; ++i_coef) {
    { const int _e13 = n_points;
    for (ic = 1; ic <= _e13; ++ic) {
      coefs_q_vap(ic, i_coef) = zero;
    } }
  } }
  { const int _e14 = n_points;
  for (ic = 1; ic <= _e14; ++ic) {
    lrcp(ic) = (l_con(ic) / cp_tot(ic));
  } }
  { const int _e15 = n_cond_species_liq;
  for (i_liq = 1; i_liq <= _e15; ++i_liq) {
    if ((nc(i_liq) > 0)) {
      if (l_full_do(i_liq)) {
        { const int _e16 = n_points;
        for (ic = 1; ic <= _e16; ++ic) {
          kt_cp(ic) = (kt_cond(ic, i_liq) * ((cp_dry + (cp_vap * q_vap(ic)))));
        } }
        { const int _e17 = n_points;
        for (ic = 1; ic <= _e17; ++ic) {
          kt_cp(ic) = fmax2(kt_cp(ic), sqrt_min_float);
        } }
        { const int _e18 = n_points;
        for (ic = 1; ic <= _e18; ++ic) {
          fall_term(ic) = (((((q_loc_cond(ic, i_liq) * cp_liq) * ((wind_w(ic) - wf_cond(ic, i_liq)))) / delta_z(ic))) / ((kt_cp(ic) / delta_t(ic))));
        } }
        { const int _e19 = n_points;
        for (ic = 1; ic <= _e19; ++ic) {
          fall_term(ic) = fmin2(fall_term(ic), one);
        } }
        { const int _e20 = n_points;
        for (ic = 1; ic <= _e20; ++ic) {
          coefs_cond(ic, i_q, i_liq) = (kq_cond(ic, i_liq) / ((one + (((kq_cond(ic, i_liq) * l_con(ic)) * dqsatdt_liq(ic)) / kt_cp(ic)))));
        } }
        { const int _e21 = n_points;
        for (ic = 1; ic <= _e21; ++ic) {
          coefs_cond(ic, i_t, i_liq) = ((dqsatdt_liq(ic) * coefs_cond(ic, i_q, i_liq)) * (((-one) + fall_term(ic))));
        } }
        { const int _e22 = n_points;
        for (ic = 1; ic <= _e22; ++ic) {
          coefs_cond(ic, i_0, i_liq) = (((dqsatdt_liq(ic) * coefs_cond(ic, i_q, i_liq)) * fall_term(ic)) * ((ref_temp(ic) - prev_temp(ic))));
        } }
        { const int _e23 = n_coefs;
        for (i_coef = 1; i_coef <= _e23; ++i_coef) {
          { const int _e24 = n_points;
          for (ic = 1; ic <= _e24; ++ic) {
            coefs_q_vap(ic, i_coef) = (coefs_q_vap(ic, i_coef) + coefs_cond(ic, i_coef, i_liq));
          } }
        } }
        { const int _e25 = n_coefs;
        for (i_coef = 1; i_coef <= _e25; ++i_coef) {
          { const int _e26 = n_points;
          for (ic = 1; ic <= _e26; ++ic) {
            coefs_temp(ic, i_coef) = (coefs_temp(ic, i_coef) + (coefs_cond(ic, i_coef, i_liq) * lrcp(ic)));
          } }
        } }
      } else {
        throw std::runtime_error("calc_phase_change_coefs: lines 260-293 not ported (not run in the BOMEX reference)");
      }
    }
  } }
  { const int _e27 = n_points;
  for (ic = 1; ic <= _e27; ++ic) {
    lrcp(ic) = (l_sub(ic) / cp_tot(ic));
  } }
  { const int _e28 = n_cond_species;
  for (i_ice = (n_cond_species_liq + 1); i_ice <= _e28; ++i_ice) {
    if ((nc(i_ice) > 0)) {
      if (l_full_do(i_ice)) {
        { const int _e29 = n_points;
        for (ic = 1; ic <= _e29; ++ic) {
          kt_cp(ic) = (kt_cond(ic, i_ice) * ((cp_dry + (cp_vap * q_vap(ic)))));
        } }
        { const int _e30 = n_points;
        for (ic = 1; ic <= _e30; ++ic) {
          kt_cp(ic) = fmax2(kt_cp(ic), sqrt_min_float);
        } }
        { const int _e31 = n_points;
        for (ic = 1; ic <= _e31; ++ic) {
          fall_term(ic) = (((((q_loc_cond(ic, i_ice) * cp_ice) * ((wind_w(ic) - wf_cond(ic, i_ice)))) / delta_z(ic))) / ((kt_cp(ic) / delta_t(ic))));
        } }
        { const int _e32 = n_points;
        for (ic = 1; ic <= _e32; ++ic) {
          fall_term(ic) = fmin2(fall_term(ic), one);
        } }
        { const int _e33 = n_points;
        for (ic = 1; ic <= _e33; ++ic) {
          coefs_cond(ic, i_q, i_ice) = (kq_cond(ic, i_ice) / ((one + (((kq_cond(ic, i_ice) * l_sub(ic)) * dqsatdt_ice(ic)) / kt_cp(ic)))));
        } }
        { const int _e34 = n_points;
        for (ic = 1; ic <= _e34; ++ic) {
          coefs_cond(ic, i_t, i_ice) = ((dqsatdt_ice(ic) * coefs_cond(ic, i_q, i_ice)) * (((-one) + fall_term(ic))));
        } }
        { const int _e35 = n_points;
        for (ic = 1; ic <= _e35; ++ic) {
          coefs_cond(ic, i_0, i_ice) = ((dqsatdt_ice(ic) * coefs_cond(ic, i_q, i_ice)) * ((((fall_term(ic) * ((ref_temp(ic) - prev_temp(ic)))) - (l_fus(ic) * ((dq_frz_cond(ic, i_ice) / kt_cp(ic))))) - (((qsat_ice_ref(ic) - qsat_liq_ref(ic))) / dqsatdt_ice(ic)))));
        } }
        { const int _e36 = n_points;
        for (ic = 1; ic <= _e36; ++ic) {
          coefs_melt(ic, i_q, i_ice) = ((kq_cond(ic, i_ice) * l_sub(ic)) / l_fus(ic));
        } }
        { const int _e37 = n_points;
        for (ic = 1; ic <= _e37; ++ic) {
          coefs_melt(ic, i_t, i_ice) = ((kt_cond(ic, i_ice) * ((cp_dry + (cp_vap * q_vap(ic))))) / l_fus(ic));
        } }
        { const int _e38 = n_points;
        for (ic = 1; ic <= _e38; ++ic) {
          coefs_melt(ic, i_0, i_ice) = (((((coefs_melt(ic, i_t, i_ice) + (coefs_melt(ic, i_q, i_ice) * dqsatdt_ice(ic)))) * ((ref_temp(ic) - melt_temp))) - (coefs_melt(ic, i_q, i_ice) * ((qsat_ice_ref(ic) - qsat_liq_ref(ic))))) + dq_frz_cond(ic, i_ice));
        } }
        { const int _e39 = n_points;
        for (ic = 1; ic <= _e39; ++ic) {
          coefs_cond_m(ic, i_q, i_ice) = kq_cond(ic, i_ice);
        } }
        { const int _e40 = n_points;
        for (ic = 1; ic <= _e40; ++ic) {
          coefs_cond_m(ic, i_t, i_ice) = zero;
        } }
        { const int _e41 = n_points;
        for (ic = 1; ic <= _e41; ++ic) {
          coefs_cond_m(ic, i_0, i_ice) = (-(kq_cond(ic, i_ice) * (((qsat_ice_ref(ic) - qsat_liq_ref(ic)) + (dqsatdt_ice(ic) * ((melt_temp - ref_temp(ic))))))));
        } }
        { const int _e42 = n_coefs;
        for (i_coef = 1; i_coef <= _e42; ++i_coef) {
          { const int _e43 = n_points;
          for (ic = 1; ic <= _e43; ++ic) {
            coefs_q_vap(ic, i_coef) = (coefs_q_vap(ic, i_coef) + coefs_cond(ic, i_coef, i_ice));
          } }
        } }
        { const int _e44 = n_coefs;
        for (i_coef = 1; i_coef <= _e44; ++i_coef) {
          { const int _e45 = n_points;
          for (ic = 1; ic <= _e45; ++ic) {
            coefs_temp(ic, i_coef) = (coefs_temp(ic, i_coef) + (coefs_cond(ic, i_coef, i_ice) * lrcp(ic)));
          } }
        } }
      } else {
        throw std::runtime_error("calc_phase_change_coefs: lines 421-479 not ported (not run in the BOMEX reference)");
      }
    }
  } }
  return;
}

}  // namespace lfric::physics::cm
