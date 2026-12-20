// def_cld (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

struct strcld {
  int n_cloud_type;
  int n_condensed;
  Fal<int, 1> type_condensed;
  Fal<int, 1> i_cloud_type;
  Fal<int, 1> i_condensed_param;
  Fal<int, 1> condensed_n_phf;
  double dp_corr_strat;
  double dp_corr_conv;
  Fal<double, 2> w_cloud;
  Fal<double, 3> frac_cloud;
  Fal<double, 3> condensed_mix_ratio;
  Fal<double, 3> condensed_dim_char;
  Fal<double, 3> condensed_param_list;
  Fal<double, 2> c_cloud;
  Fal<double, 2> c_ratio;
  Fal<double, 3> condensed_rel_var_dens;
  int n_opt_level_drop_prsc;
  int n_phase_term_drop_prsc;
  int n_opt_level_ice_prsc;
  int n_phase_term_ice_prsc;
  Fal<double, 2> drop_pressure_prsc;
  Fal<double, 3> drop_absorption_prsc;
  Fal<double, 3> drop_scattering_prsc;
  Fal<double, 4> drop_phase_fnc_prsc;
  Fal<double, 2> ice_pressure_prsc;
  Fal<double, 3> ice_absorption_prsc;
  Fal<double, 3> ice_scattering_prsc;
  Fal<double, 4> ice_phase_fnc_prsc;
  Fal<double, 4> c_sub;
  Fal<double, 1> frac_cloudy;
  Fal<int, 1> n_subcol_cld;
  Fal<int, 2> subcol_k;
  Fal<int, 2> first_subcol_k;
  Fal<int, 1> subcol_reorder;
};

void deallocate_cld_mcica(strcld& cld);
void deallocate_cld_prsc(strcld& cld);
void deallocate_cld(strcld& cld);
void allocate_cld(strcld& cld, strdim& dimen, strspecdata& sp);
void allocate_cld_prsc(strcld& cld, strdim& dimen, strspecdata& sp);
void allocate_cld_mcica(strcld& cld, strdim& dimen, strspecdata& sp);

}  // namespace lfric::physics
