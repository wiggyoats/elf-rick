// def_out (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

struct strout {
  Fal<double, 3> flux_direct;
  Fal<double, 3> flux_down;
  Fal<double, 3> flux_up;
  Fal<double, 3> flux_div;
  Fal<double, 3> flux_direct_clear;
  Fal<double, 3> flux_down_clear;
  Fal<double, 3> flux_up_clear;
  Fal<double, 3> flux_div_clear;
  Fal<double, 3> flux_direct_div;
  Fal<double, 3> flux_direct_sph;
  Fal<double, 3> flux_direct_clear_div;
  Fal<double, 3> flux_direct_clear_sph;
  Fal<double, 4> radiance;
  Fal<double, 3> photolysis;
  Fal<double, 1> solar_tail_flux;
  Fal<double, 3> contrib_funci;
  Fal<double, 3> contrib_funcf;
  Fal<double, 3> flux_up_tile;
  Fal<double, 3> flux_up_blue_tile;
  Fal<double, 1> flux_direct_blue_surf;
  Fal<double, 1> flux_down_blue_surf;
  Fal<double, 1> flux_up_blue_surf;
  Fal<double, 3> flux_direct_band;
  Fal<double, 3> flux_direct_div_band;
  Fal<double, 3> flux_direct_sph_band;
  Fal<double, 3> flux_down_band;
  Fal<double, 3> flux_up_band;
  Fal<double, 3> flux_div_band;
  Fal<double, 3> flux_direct_clear_band;
  Fal<double, 3> flux_direct_clear_div_band;
  Fal<double, 3> flux_direct_clear_sph_band;
  Fal<double, 3> flux_down_clear_band;
  Fal<double, 3> flux_up_clear_band;
  Fal<double, 3> flux_div_clear_band;
  Fal<double, 3> contrib_funci_band;
  Fal<double, 3> contrib_funcf_band;
  Fal<double, 3> actinic_flux;
  Fal<double, 3> actinic_flux_clear;
  Fal<double, 3> actinic_flux_band;
  Fal<double, 3> actinic_flux_clear_band;
  Fal<double, 4> photolysis_rate;
  Fal<double, 4> photolysis_rate_clear;
  Fal<double, 4> photolysis_div;
  Fal<double, 4> photolysis_div_clear;
  Fal<double, 1> tot_cloud_cover;
  Fal<double, 2> cloud_absorptivity;
  Fal<double, 2> cloud_weight_absorptivity;
  Fal<double, 2> ls_cloud_absorptivity;
  Fal<double, 2> ls_cloud_weight_absorptivity;
  Fal<double, 2> cnv_cloud_absorptivity;
  Fal<double, 2> cnv_cloud_weight_absorptivity;
  Fal<double, 2> cloud_extinction;
  Fal<double, 2> cloud_weight_extinction;
  Fal<double, 2> ls_cloud_extinction;
  Fal<double, 2> ls_cloud_weight_extinction;
  Fal<double, 2> cnv_cloud_extinction;
  Fal<double, 2> cnv_cloud_weight_extinction;
  Fal<double, 3> aerosol_absorption_band;
  Fal<double, 3> aerosol_scattering_band;
  Fal<double, 3> aerosol_asymmetry_band;
  Fal<double, 3> spherical_path;
};

void deallocate_out(strout& radout);
void allocate_out(strout& radout, strctrl& control, strdim& dimen, strspecdata& sp);

}  // namespace lfric::physics
