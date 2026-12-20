// calc_env_region_tq_nb (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_env_region_tq_nb.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/subregion_mod.hpp"
#include "science/physics_schemes/comorph/modules/cloudfracs_type_mod.hpp"

namespace lfric::physics::cm {

// calc_env_region_tq_nb (calc_env_region_tq_nb.f90 lines 47-599)
void calc_env_region_tq_nb(int n_points, int n_points_super, float* temperature_p, float* q_vap_p, float* cloudfracs_p, float* qc_tot_p, float* q_cond_loc_p, float* qsat_liq_p, float* dqsatdt_liq_p, float* qsat_ice_p, float* dqsatdt_ice_p, float* dtv_dt_p, float* dtv_dqv_p, float* dtv_dqc_p, float* frac_r_p, float* temperature_r_p, float* q_vap_r_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::min_delta;
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::n_cond_species_liq;
  using comorph_constants_mod::cond_params;
  using comorph_constants_mod::i_sg_homog;
  using comorph_constants_mod::i_sg_frac_liq;
  using comorph_constants_mod::i_sg_frac_ice;
  using comorph_constants_mod::i_sg_frac_prec;
  using comorph_constants_mod::melt_temp;
  using subregion_mod::n_regions;
  using subregion_mod::i_dry;
  using subregion_mod::i_liq;
  using subregion_mod::i_mph;
  using subregion_mod::i_icr;
  using cloudfracs_type_mod::n_cloudfracs;
  using cloudfracs_type_mod::i_frac_liq;
  V1<float> temperature{temperature_p, 1};
  V1<float> q_vap{q_vap_p, 1};
  V2<float> cloudfracs{cloudfracs_p, 1, (n_points_super), 1, (n_cloudfracs)};
  V1<float> qc_tot{qc_tot_p, 1};
  V2<float> q_cond_loc{q_cond_loc_p, 1, (n_points), 1, (n_cond_species)};
  V1<float> qsat_liq{qsat_liq_p, 1};
  V1<float> dqsatdt_liq{dqsatdt_liq_p, 1};
  V1<float> qsat_ice{qsat_ice_p, 1};
  V1<float> dqsatdt_ice{dqsatdt_ice_p, 1};
  V1<float> dtv_dt{dtv_dt_p, 1};
  V1<float> dtv_dqv{dtv_dqv_p, 1};
  V1<float> dtv_dqc{dtv_dqc_p, 1};
  V2<float> frac_r{frac_r_p, 1, (n_points), 1, (n_regions)};
  V2<float> temperature_r{temperature_r_p, 1, (n_points), 1, (n_regions)};
  V2<float> q_vap_r{q_vap_r_p, 1, (n_points), 1, (n_regions)};
  [[maybe_unused]] A1<float> dtv_dqsat_liq(1, n_points);
  [[maybe_unused]] A1<float> dtv_dqsat_ice(1, n_points);
  [[maybe_unused]] A2<float> qc_tot_loc(1, n_points, 1, n_regions);
  [[maybe_unused]] A2<float> qc_excess(1, n_points, 1, n_regions);
  [[maybe_unused]] float qc_excess_noliq = uninit_value<float>();
  [[maybe_unused]] A1<float> q_ice_loc(1, n_points);
  [[maybe_unused]] A1<float> supersat(1, n_points);
  [[maybe_unused]] A1<float> temperature_noliq(1, n_points);
  [[maybe_unused]] A1<float> q_vap_noliq(1, n_points);
  [[maybe_unused]] float qc_icr = uninit_value<float>();
  [[maybe_unused]] float tmp = uninit_value<float>();
  [[maybe_unused]] float ice_frac_icr = uninit_value<float>();
  [[maybe_unused]] float q_lim = uninit_value<float>();
  [[maybe_unused]] int nc = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic(1, n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_cond = uninit_value<int>();
  [[maybe_unused]] int i_region = uninit_value<int>();
  { const int _e1 = n_regions;
  for (i_region = 1; i_region <= _e1; ++i_region) {
    { const int _e2 = n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      qc_tot_loc(ic, i_region) = zero;
    } }
  } }
  { const int _e3 = n_cond_species;
  for (i_cond = 1; i_cond <= _e3; ++i_cond) {
    { const auto _c4 = cond_params(i_cond).pt->i_sg;
    if (_c4 == i_sg_homog) {
      throw std::runtime_error("calc_env_region_tq_nb: lines 176-181 not ported (not run in the BOMEX reference)");
    }
    else if (_c4 == i_sg_frac_liq) {
      { const int _e5 = n_points;
      for (ic = 1; ic <= _e5; ++ic) {
        qc_tot_loc(ic, i_liq) = (qc_tot_loc(ic, i_liq) + q_cond_loc(ic, i_cond));
        qc_tot_loc(ic, i_mph) = (qc_tot_loc(ic, i_mph) + q_cond_loc(ic, i_cond));
      } }
    }
    else if (_c4 == i_sg_frac_ice) {
      { const int _e6 = n_points;
      for (ic = 1; ic <= _e6; ++ic) {
        qc_tot_loc(ic, i_mph) = (qc_tot_loc(ic, i_mph) + q_cond_loc(ic, i_cond));
        qc_tot_loc(ic, i_icr) = (qc_tot_loc(ic, i_icr) + q_cond_loc(ic, i_cond));
      } }
    }
    else if (_c4 == i_sg_frac_prec) {
      { const int _e7 = n_points;
      for (ic = 1; ic <= _e7; ++ic) {
        qc_tot_loc(ic, i_liq) = (qc_tot_loc(ic, i_liq) + q_cond_loc(ic, i_cond));
        qc_tot_loc(ic, i_mph) = (qc_tot_loc(ic, i_mph) + q_cond_loc(ic, i_cond));
        qc_tot_loc(ic, i_icr) = (qc_tot_loc(ic, i_icr) + q_cond_loc(ic, i_cond));
      } }
    }
    }
  } }
  { const int _e8 = n_regions;
  for (i_region = 1; i_region <= _e8; ++i_region) {
    { const int _e9 = n_points;
    for (ic = 1; ic <= _e9; ++ic) {
      qc_excess(ic, i_region) = (qc_tot_loc(ic, i_region) - qc_tot(ic));
    } }
  } }
  { const int _e10 = n_points;
  for (ic = 1; ic <= _e10; ++ic) {
    dtv_dqsat_liq(ic) = (dtv_dt(ic) / dqsatdt_liq(ic));
  } }
  if ([&]() { for (int _i11 = 1; _i11 <= n_points; ++_i11) if ((temperature(_i11) < melt_temp)) return true; return false; }()) {
    { const int _e12 = n_points;
    for (ic = 1; ic <= _e12; ++ic) {
      dtv_dqsat_ice(ic) = (dtv_dt(ic) / dqsatdt_ice(ic));
    } }
  }
  { const int _e13 = n_points;
  for (ic = 1; ic <= _e13; ++ic) {
    supersat(ic) = fmax2(zero, (q_vap(ic) - qsat_liq(ic)));
  } }
  nc = 0;
  { const int _e14 = n_points;
  for (ic = 1; ic <= _e14; ++ic) {
    if ((frac_r(ic, i_liq) > min_delta)) {
      nc = (nc + 1);
      index_ic(nc) = ic;
    }
  } }
  if ((nc > 0)) {
    { const int _e15 = nc;
    for (ic2 = 1; ic2 <= _e15; ++ic2) {
      ic = index_ic(ic2);
      q_vap_r(ic, i_liq) = (((((((qsat_liq(ic) + supersat(ic))) * dtv_dqsat_liq(ic)) + (q_vap(ic) * dtv_dqv(ic))) - (qc_excess(ic, i_liq) * dtv_dqc(ic)))) / ((dtv_dqsat_liq(ic) + dtv_dqv(ic))));
    } }
  }
  nc = 0;
  { const int _e16 = n_points;
  for (ic = 1; ic <= _e16; ++ic) {
    if ((frac_r(ic, i_mph) > min_delta)) {
      nc = (nc + 1);
      index_ic(nc) = ic;
    }
  } }
  if ((nc > 0)) {
    { const int _e17 = nc;
    for (ic2 = 1; ic2 <= _e17; ++ic2) {
      ic = index_ic(ic2);
      q_vap_r(ic, i_mph) = (((((((qsat_liq(ic) + supersat(ic))) * dtv_dqsat_liq(ic)) + (q_vap(ic) * dtv_dqv(ic))) - (qc_excess(ic, i_mph) * dtv_dqc(ic)))) / ((dtv_dqsat_liq(ic) + dtv_dqv(ic))));
    } }
  }
  { const int _e18 = n_points;
  for (ic = 1; ic <= _e18; ++ic) {
    temperature_noliq(ic) = temperature(ic);
    q_vap_noliq(ic) = q_vap(ic);
  } }
  nc = 0;
  { const int _e19 = n_points;
  for (ic = 1; ic <= _e19; ++ic) {
    if (((((frac_r(ic, i_liq) > min_delta) || (frac_r(ic, i_mph) > min_delta))) && (((frac_r(ic, i_dry) > min_delta) || (frac_r(ic, i_icr) > min_delta))))) {
      nc = (nc + 1);
      index_ic(nc) = ic;
    }
  } }
  if ((nc > 0)) {
    { const int _e20 = nc;
    for (ic2 = 1; ic2 <= _e20; ++ic2) {
      ic = index_ic(ic2);
      q_vap_noliq(ic) = (q_vap(ic) - ((((frac_r(ic, i_liq) * ((q_vap_r(ic, i_liq) - q_vap(ic)))) + (frac_r(ic, i_mph) * ((q_vap_r(ic, i_mph) - q_vap(ic)))))) / ((one - cloudfracs(ic, i_frac_liq)))));
    } }
    { const int _e21 = nc;
    for (ic2 = 1; ic2 <= _e21; ++ic2) {
      ic = index_ic(ic2);
      if ((q_vap_noliq(ic) < zero)) {
        tmp = (q_vap(ic) / (((frac_r(ic, i_liq) * q_vap_r(ic, i_liq)) + (frac_r(ic, i_mph) * q_vap_r(ic, i_mph)))));
        if ((frac_r(ic, i_liq) > min_delta)) {
          q_vap_r(ic, i_liq) = (q_vap_r(ic, i_liq) * tmp);
        }
        if ((frac_r(ic, i_mph) > min_delta)) {
          q_vap_r(ic, i_mph) = (q_vap_r(ic, i_mph) * tmp);
        }
        q_vap_noliq(ic) = zero;
      }
    } }
    { const int _e22 = nc;
    for (ic2 = 1; ic2 <= _e22; ++ic2) {
      ic = index_ic(ic2);
      qc_excess_noliq = (-((((frac_r(ic, i_liq) * qc_excess(ic, i_liq)) + (frac_r(ic, i_mph) * qc_excess(ic, i_mph)))) / ((one - cloudfracs(ic, i_frac_liq)))));
      temperature_noliq(ic) = (temperature(ic) - ((((((q_vap_noliq(ic) - q_vap(ic))) * dtv_dqv(ic)) + (qc_excess_noliq * dtv_dqc(ic)))) / dtv_dt(ic)));
    } }
  }
  { const int _e23 = n_points;
  for (ic = 1; ic <= _e23; ++ic) {
    q_ice_loc(ic) = zero;
  } }
  { const int _e24 = n_cond_species;
  for (i_cond = (n_cond_species_liq + 1); i_cond <= _e24; ++i_cond) {
    { const int _e25 = n_points;
    for (ic = 1; ic <= _e25; ++ic) {
      q_ice_loc(ic) = (q_ice_loc(ic) + q_cond_loc(ic, i_cond));
    } }
  } }
  { const int _e26 = n_points;
  for (ic = 1; ic <= _e26; ++ic) {
    if (((frac_r(ic, i_icr) > min_delta) && (frac_r(ic, i_dry) > min_delta))) {
      q_vap_r(ic, i_icr) = (((((qsat_liq(ic) * dtv_dqsat_liq(ic)) + (q_vap(ic) * dtv_dqv(ic))) - (qc_excess(ic, i_icr) * dtv_dqc(ic)))) / ((dtv_dqsat_liq(ic) + dtv_dqv(ic))));
      if ((((temperature_noliq(ic) < melt_temp) && (temperature(ic) < melt_temp)) && (q_ice_loc(ic) > zero))) {
        ice_frac_icr = (q_ice_loc(ic) / qc_tot_loc(ic, i_icr));
        q_vap_r(ic, i_icr) = ((((one - ice_frac_icr)) * q_vap_r(ic, i_icr)) + (ice_frac_icr * ((((((qsat_ice(ic) * dtv_dqsat_ice(ic)) + (q_vap(ic) * dtv_dqv(ic))) - (qc_excess(ic, i_icr) * dtv_dqc(ic)))) / ((dtv_dqsat_ice(ic) + dtv_dqv(ic)))))));
      }
      qc_icr = (qc_tot_loc(ic, i_icr) - qc_tot_loc(ic, i_dry));
      if ((q_vap_noliq(ic) > q_vap_r(ic, i_icr))) {
        q_vap_r(ic, i_icr) = fmax2(q_vap_r(ic, i_icr), (q_vap_noliq(ic) - ((qc_icr * frac_r(ic, i_dry)) / ((frac_r(ic, i_icr) + frac_r(ic, i_dry))))));
      } else {
        q_vap_r(ic, i_icr) = fmin2(q_vap_r(ic, i_icr), (q_vap_noliq(ic) + ((qc_icr * frac_r(ic, i_dry)) / ((frac_r(ic, i_icr) + frac_r(ic, i_dry))))));
      }
      q_lim = (((((((qsat_liq(ic) + supersat(ic))) * dtv_dqsat_liq(ic)) + (q_vap(ic) * dtv_dqv(ic))) - (qc_excess(ic, i_dry) * dtv_dqc(ic)))) / ((dtv_dqsat_liq(ic) + dtv_dqv(ic))));
      q_lim = (q_vap_noliq(ic) + (((frac_r(ic, i_dry) / frac_r(ic, i_icr))) * ((q_vap_noliq(ic) - q_lim))));
      q_vap_r(ic, i_icr) = fmax2(q_vap_r(ic, i_icr), q_lim);
      q_lim = (((((((qsat_liq(ic) + supersat(ic))) * dtv_dqsat_liq(ic)) + (q_vap(ic) * dtv_dqv(ic))) - (qc_excess(ic, i_icr) * dtv_dqc(ic)))) / ((dtv_dqsat_liq(ic) + dtv_dqv(ic))));
      q_vap_r(ic, i_icr) = fmin2(q_vap_r(ic, i_icr), q_lim);
      q_vap_r(ic, i_icr) = fmax2(q_vap_r(ic, i_icr), zero);
      q_vap_r(ic, i_dry) = (q_vap_noliq(ic) + (((frac_r(ic, i_icr) / frac_r(ic, i_dry))) * ((q_vap_noliq(ic) - q_vap_r(ic, i_icr)))));
      if ((q_vap_r(ic, i_dry) < zero)) {
        q_vap_r(ic, i_icr) = (((one + ((frac_r(ic, i_dry) / frac_r(ic, i_icr))))) * q_vap_noliq(ic));
        q_vap_r(ic, i_dry) = zero;
      }
    } else {
      if ((frac_r(ic, i_icr) > min_delta)) {
        q_vap_r(ic, i_icr) = q_vap_noliq(ic);
      }
      if ((frac_r(ic, i_dry) > min_delta)) {
        q_vap_r(ic, i_dry) = q_vap_noliq(ic);
      }
    }
  } }
  { const int _e27 = n_regions;
  for (i_region = 1; i_region <= _e27; ++i_region) {
    nc = 0;
    { const int _e28 = n_points;
    for (ic = 1; ic <= _e28; ++ic) {
      if ((frac_r(ic, i_region) > min_delta)) {
        nc = (nc + 1);
        index_ic(nc) = ic;
      }
    } }
    if ((nc > 0)) {
      { const int _e29 = nc;
      for (ic2 = 1; ic2 <= _e29; ++ic2) {
        ic = index_ic(ic2);
        temperature_r(ic, i_region) = (temperature(ic) - ((((((q_vap_r(ic, i_region) - q_vap(ic))) * dtv_dqv(ic)) + (qc_excess(ic, i_region) * dtv_dqc(ic)))) / dtv_dt(ic)));
      } }
    }
  } }
  return;
}

}  // namespace lfric::physics::cm
