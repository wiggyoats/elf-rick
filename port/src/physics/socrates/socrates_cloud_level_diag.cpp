// socrates_cloud_level_diag (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/socrates_cloud_level_diag.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"

namespace lfric::physics {

// cloud_level_diag (socrates_cloud_level_diag.f90 lines 36-379)
void cloud_level_diag(strctrl& control, strdim& dimen, stratm& atm, strcld& cld, lg l_all_temps, Fa<int, 1> list_a, Fa<double, 1> weighted_diag_a, Fa<double, 1> sum_weight_diag_a) {
  using errormessagelength_mod::errormessagelength;
  using rad_pcf::i_normal;
  using rad_pcf::i_err_fatal;
  using rad_pcf::ip_cloud_homogen;
  using rad_pcf::ip_cloud_ice_water;
  using rad_pcf::ip_cloud_conv_strat;
  using rad_pcf::ip_cloud_csiw;
  using rad_pcf::ip_cloud_combine_homogen;
  using rad_pcf::ip_cloud_combine_ice_water;
  using rad_pcf::ip_cloud_split_homogen;
  using rad_pcf::ip_cloud_split_ice_water;
  using rad_pcf::ip_clcmp_st_water;
  using rad_pcf::ip_clcmp_cnv_water;
  using rad_pcf::ip_cloud_mix_random;
  using rad_pcf::ip_cloud_type_water;
  using rad_pcf::ip_cloud_type_strat;
  using rad_pcf::ip_cloud_type_conv;
  using rad_pcf::ip_cloud_type_sw;
  using rad_pcf::ip_cloud_type_si;
  using rad_pcf::ip_cloud_type_cw;
  using rad_pcf::ip_cloud_type_ci;
  Fa<int, 1> list = list_a.rebase(1);
  Fa<double, 1> weighted_diag = weighted_diag_a;
  Fa<double, 1> sum_weight_diag = sum_weight_diag_a;
  const std::string routinename = "CLOUD_LEVEL_DIAG";
  constexpr double tm = 273.15;
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] Fal<double, 1> trans_overlying_space; trans_overlying_space.allocate(1, atm.n_profile);
  [[maybe_unused]] Fal<double, 1> area_exposed; area_exposed.allocate(1, atm.n_profile);
  [[maybe_unused]] Fal<double, 1> area_exposed_st; area_exposed_st.allocate(1, atm.n_profile);
  [[maybe_unused]] Fal<double, 1> area_exposed_cnv; area_exposed_cnv.allocate(1, atm.n_profile);
  [[maybe_unused]] Fal<double, 1> area_clear_above; area_clear_above.allocate(1, atm.n_profile);
  [[maybe_unused]] Fal<double, 1> area_strat; area_strat.allocate(1, atm.n_profile);
  [[maybe_unused]] Fal<double, 1> area_strat_above; area_strat_above.allocate(1, atm.n_profile);
  [[maybe_unused]] Fal<double, 1> area_conv; area_conv.allocate(1, atm.n_profile);
  [[maybe_unused]] Fal<double, 1> area_conv_above; area_conv_above.allocate(1, atm.n_profile);
  [[maybe_unused]] Fal<double, 1> area_clear_clear; area_clear_clear.allocate(1, atm.n_profile);
  [[maybe_unused]] Fal<double, 1> area_clear; area_clear.allocate(1, atm.n_profile);
  [[maybe_unused]] Fal<double, 1> area_uncorrelated; area_uncorrelated.allocate(1, atm.n_profile);
  [[maybe_unused]] Fal<double, 1> chi_cnv; chi_cnv.allocate(1, atm.n_profile);
  [[maybe_unused]] Fal<double, 1> chi_st; chi_st.allocate(1, atm.n_profile);
  static int ierr = i_normal;
  std::string cmessage(errormessagelength, ' ');
  { const int _e1 = atm.n_profile;
  for (l = 1; l <= _e1; ++l) {
    weighted_diag(list(l)) = 0.0;
    sum_weight_diag(list(l)) = 0.0;
  } }
  if ((!control.l_cloud)) {
    return;
  }
  { const int _e2 = atm.n_profile;
  for (l = 1; l <= _e2; ++l) {
    trans_overlying_space(l) = 1.0;
    area_clear_above(l) = 1.0;
  } }
  { const auto _c3 = control.i_cloud_representation;
  if (_c3 == ip_cloud_conv_strat || _c3 == ip_cloud_split_homogen || _c3 == ip_cloud_csiw || _c3 == ip_cloud_split_ice_water) {
    { const int _e4 = atm.n_profile;
    for (l = 1; l <= _e4; ++l) {
      area_strat_above(l) = 0.0;
      area_conv_above(l) = 0.0;
    } }
  }
  }
  { const int _e5 = atm.n_layer;
  for (i = dimen.id_cloud_top; i <= _e5; ++i) {
    { const int _e6 = atm.n_profile;
    for (l = 1; l <= _e6; ++l) {
      area_clear(l) = (1.0 - cld.w_cloud(l, i));
    } }
    if ((control.i_cloud == ip_cloud_mix_random)) {
      { const int _e7 = atm.n_profile;
      for (l = 1; l <= _e7; ++l) {
        area_exposed(l) = (cld.w_cloud(l, i) * area_clear_above(l));
      } }
    } else {
      { const int _e8 = atm.n_profile;
      for (l = 1; l <= _e8; ++l) {
        area_exposed(l) = fmax2(0.0, (((cld.w_cloud(l, i) + area_clear_above(l)) - 1.0)));
      } }
    }
    { const auto _c9 = control.i_cloud_representation;
    if (_c9 == ip_cloud_homogen || _c9 == ip_cloud_combine_homogen) {
      { const int _e10 = atm.n_profile;
      for (l = 1; l <= _e10; ++l) {
        if (((cld.condensed_mix_ratio(l, i, ip_clcmp_st_water) > 0.0) && ((((atm.t(l, i) > tm)) || l_all_temps)))) {
          weighted_diag(list(l)) = (weighted_diag(list(l)) + static_cast<double>(((trans_overlying_space(l) * area_exposed(l)) * cld.condensed_dim_char(l, i, ip_clcmp_st_water))));
          sum_weight_diag(list(l)) = (sum_weight_diag(list(l)) + static_cast<double>((trans_overlying_space(l) * area_exposed(l))));
        }
      } }
    }
    else if (_c9 == ip_cloud_ice_water || _c9 == ip_cloud_combine_ice_water) {
      { const int _e11 = atm.n_profile;
      for (l = 1; l <= _e11; ++l) {
        if ((((atm.t(l, i) > tm)) || l_all_temps)) {
          weighted_diag(list(l)) = (weighted_diag(list(l)) + static_cast<double>((((trans_overlying_space(l) * area_exposed(l)) * cld.frac_cloud(l, i, ip_cloud_type_water)) * cld.condensed_dim_char(l, i, ip_clcmp_st_water))));
          sum_weight_diag(list(l)) = (sum_weight_diag(list(l)) + static_cast<double>(((trans_overlying_space(l) * area_exposed(l)) * cld.frac_cloud(l, i, ip_cloud_type_water))));
        }
      } }
    }
    else if (_c9 == ip_cloud_conv_strat || _c9 == ip_cloud_split_homogen) {
      { const int _e12 = atm.n_profile;
      for (l = 1; l <= _e12; ++l) {
        area_strat(l) = (cld.w_cloud(l, i) * cld.frac_cloud(l, i, ip_cloud_type_strat));
        area_conv(l) = (cld.w_cloud(l, i) * cld.frac_cloud(l, i, ip_cloud_type_conv));
        area_uncorrelated(l) = (((1.0 - fmin2(area_clear(l), area_clear_above(l))) - fmin2(area_strat(l), area_strat_above(l))) - fmin2(area_conv(l), area_conv_above(l)));
        area_exposed_st(l) = fmax2(0.0, (area_strat(l) - area_strat_above(l)));
        area_exposed_st(l) = fmax2(0.0, (area_exposed_st(l) * ((area_clear_above(l) - area_clear(l)))));
        if ((area_uncorrelated(l) > 0.0)) {
          area_exposed_st(l) = (area_exposed_st(l) / area_uncorrelated(l));
        }
        area_exposed_cnv(l) = (area_exposed(l) - area_exposed_st(l));
      } }
      { const int _e13 = atm.n_profile;
      for (l = 1; l <= _e13; ++l) {
        if ((cld.condensed_mix_ratio(l, i, ip_clcmp_cnv_water) > 0.0)) {
          chi_cnv(l) = 1.0;
        } else {
          chi_cnv(l) = 0.0;
        }
        if ((cld.condensed_mix_ratio(l, i, ip_clcmp_st_water) > 0.0)) {
          chi_st(l) = 1.0;
        } else {
          chi_st(l) = 0.0;
        }
      } }
      { const int _e14 = atm.n_profile;
      for (l = 1; l <= _e14; ++l) {
        if ((((atm.t(l, i) > tm)) || l_all_temps)) {
          weighted_diag(list(l)) = (weighted_diag(list(l)) + static_cast<double>((trans_overlying_space(l) * ((((area_exposed_cnv(l) * chi_cnv(l)) * cld.condensed_dim_char(l, i, ip_clcmp_cnv_water)) + ((area_exposed_st(l) * chi_st(l)) * cld.condensed_dim_char(l, i, ip_clcmp_st_water)))))));
          sum_weight_diag(list(l)) = (sum_weight_diag(list(l)) + static_cast<double>((trans_overlying_space(l) * (((area_exposed_cnv(l) * chi_cnv(l)) + (area_exposed_st(l) * chi_st(l)))))));
        }
      } }
    }
    else if (_c9 == ip_cloud_csiw || _c9 == ip_cloud_split_ice_water) {
      { const int _e15 = atm.n_profile;
      for (l = 1; l <= _e15; ++l) {
        area_strat(l) = (cld.w_cloud(l, i) * ((cld.frac_cloud(l, i, ip_cloud_type_sw) + cld.frac_cloud(l, i, ip_cloud_type_si))));
        area_conv(l) = (cld.w_cloud(l, i) * ((cld.frac_cloud(l, i, ip_cloud_type_cw) + cld.frac_cloud(l, i, ip_cloud_type_ci))));
        area_uncorrelated(l) = (((1.0 - fmin2(area_clear(l), area_clear_above(l))) - fmin2(area_strat(l), area_strat_above(l))) - fmin2(area_conv(l), area_conv_above(l)));
        area_exposed_st(l) = fmax2(0.0, (area_strat(l) - area_strat_above(l)));
        if ((area_uncorrelated(l) > 0.0)) {
          area_exposed_st(l) = (fmax2(0.0, (area_exposed_st(l) * ((area_clear_above(l) - area_clear(l))))) / area_uncorrelated(l));
        } else {
          area_exposed_st(l) = 0.0;
        }
        area_exposed_cnv(l) = (area_exposed(l) - area_exposed_st(l));
        if ((cld.frac_cloud(l, i, ip_cloud_type_cw) > 0.0)) {
          area_exposed_cnv(l) = (area_exposed_cnv(l) / ((1.0 + (cld.frac_cloud(l, i, ip_cloud_type_ci) / cld.frac_cloud(l, i, ip_cloud_type_cw)))));
        } else {
          area_exposed_cnv(l) = 0.0;
        }
        if ((cld.frac_cloud(l, i, ip_cloud_type_sw) > 0.0)) {
          area_exposed_st(l) = (area_exposed_st(l) / ((1.0 + (cld.frac_cloud(l, i, ip_cloud_type_si) / cld.frac_cloud(l, i, ip_cloud_type_sw)))));
        } else {
          area_exposed_st(l) = 0.0;
        }
      } }
      { const int _e16 = atm.n_profile;
      for (l = 1; l <= _e16; ++l) {
        if ((((atm.t(l, i) > tm)) || l_all_temps)) {
          weighted_diag(list(l)) = (weighted_diag(list(l)) + static_cast<double>((trans_overlying_space(l) * (((area_exposed_cnv(l) * cld.condensed_dim_char(l, i, ip_clcmp_cnv_water)) + (area_exposed_st(l) * cld.condensed_dim_char(l, i, ip_clcmp_st_water)))))));
          sum_weight_diag(list(l)) = (sum_weight_diag(list(l)) + static_cast<double>((trans_overlying_space(l) * ((area_exposed_cnv(l) + area_exposed_st(l))))));
        }
      } }
    }
    else {
      cmessage = (std::string("The diagnostic of observed Re has not been") + std::string(" implemented with this cloud representation."));
      ierr = i_err_fatal;
      throw std::runtime_error("cloud_level_diag: error exit (ereport): " + ftrim(cmessage));
    }
    }
    if ((control.i_cloud == ip_cloud_mix_random)) {
      { const int _e17 = atm.n_profile;
      for (l = 1; l <= _e17; ++l) {
        trans_overlying_space(l) = (trans_overlying_space(l) * area_clear_above(l));
      } }
    } else {
      { const int _e18 = atm.n_profile;
      for (l = 1; l <= _e18; ++l) {
        area_clear_clear(l) = fmin2(area_clear(l), area_clear_above(l));
        if ((area_clear(l) > 0.0)) {
          trans_overlying_space(l) = ((trans_overlying_space(l) * area_clear_clear(l)) / area_clear(l));
        } else {
          trans_overlying_space(l) = 0.0;
        }
      } }
    }
    { const int _e19 = atm.n_profile;
    for (l = 1; l <= _e19; ++l) {
      area_clear_above(l) = area_clear(l);
    } }
    { const auto _c20 = control.i_cloud_representation;
    if (_c20 == ip_cloud_conv_strat || _c20 == ip_cloud_split_homogen || _c20 == ip_cloud_csiw || _c20 == ip_cloud_split_ice_water) {
      { const int _e21 = atm.n_profile;
      for (l = 1; l <= _e21; ++l) {
        area_strat_above(l) = area_strat(l);
        area_conv_above(l) = area_conv(l);
      } }
    }
    }
  } }
}

}  // namespace lfric::physics
