// socrates_def_diag (SOCRATES): derived types
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/gas_list_pcf.hpp"

namespace lfric::physics {

struct strphotol {
  Fal<double, 2> rate;
  Fal<double, 2> rate_clear;
  Fal<double, 2> rate_clean;
  Fal<double, 2> rate_clear_clean;
};

struct strdiag {
  Fal<strphotol, 1> photolysis = fal_make<strphotol, 1>(frt_uninit<strphotol>(), 1, gas_list_pcf::npd_pathway);
  Fal<double, 3> photolysis_rate;
  Fal<double, 2> heating_rate;
  Fal<double, 2> flux_direct;
  Fal<double, 2> flux_down;
  Fal<double, 2> flux_up;
  Fal<double, 2> flux_direct_clear;
  Fal<double, 2> flux_down_clear;
  Fal<double, 2> flux_up_clear;
  Fal<double, 2> flux_direct_clean;
  Fal<double, 2> flux_down_clean;
  Fal<double, 2> flux_up_clean;
  Fal<double, 2> flux_direct_clear_clean;
  Fal<double, 2> flux_down_clear_clean;
  Fal<double, 2> flux_up_clear_clean;
  Fal<double, 2> flux_up_tile;
  Fal<double, 2> flux_up_blue_tile;
  Fal<double, 1> flux_direct_surf;
  Fal<double, 1> flux_down_surf;
  Fal<double, 1> flux_up_surf;
  Fal<double, 1> flux_direct_clear_surf;
  Fal<double, 1> flux_down_clear_surf;
  Fal<double, 1> flux_up_clear_surf;
  Fal<double, 1> flux_direct_clean_surf;
  Fal<double, 1> flux_down_clean_surf;
  Fal<double, 1> flux_up_clean_surf;
  Fal<double, 1> flux_direct_clear_clean_surf;
  Fal<double, 1> flux_down_clear_clean_surf;
  Fal<double, 1> flux_up_clear_clean_surf;
  Fal<double, 1> flux_direct_blue_surf;
  Fal<double, 1> flux_down_blue_surf;
  Fal<double, 1> flux_direct_uv_surf;
  Fal<double, 1> flux_down_uv_surf;
  Fal<double, 1> flux_up_uv_surf;
  Fal<double, 1> flux_direct_uv_clear_surf;
  Fal<double, 1> flux_down_uv_clear_surf;
  Fal<double, 1> flux_up_uv_clear_surf;
  double wavelength_uv = 3.2e-07;
  Fal<double, 1> flux_direct_toa;
  Fal<double, 1> flux_down_toa;
  Fal<double, 1> flux_up_toa;
  Fal<double, 1> flux_direct_clear_toa;
  Fal<double, 1> flux_down_clear_toa;
  Fal<double, 1> flux_up_clear_toa;
  Fal<double, 1> flux_direct_clean_toa;
  Fal<double, 1> flux_down_clean_toa;
  Fal<double, 1> flux_up_clean_toa;
  Fal<double, 1> flux_direct_clear_clean_toa;
  Fal<double, 1> flux_down_clear_clean_toa;
  Fal<double, 1> flux_up_clear_clean_toa;
  Fal<double, 3> flux_direct_band;
  Fal<double, 3> flux_down_band;
  Fal<double, 3> flux_up_band;
  Fal<double, 3> flux_direct_clear_band;
  Fal<double, 3> flux_down_clear_band;
  Fal<double, 3> flux_up_clear_band;
  Fal<double, 3> flux_direct_clean_band;
  Fal<double, 3> flux_down_clean_band;
  Fal<double, 3> flux_up_clean_band;
  Fal<double, 3> flux_direct_clear_clean_band;
  Fal<double, 3> flux_down_clear_clean_band;
  Fal<double, 3> flux_up_clear_clean_band;
  Fal<double, 1> total_cloud_cover;
  Fal<double, 2> total_cloud_fraction;
  Fal<double, 2> liq_frac;
  Fal<double, 2> liq_conv_frac;
  Fal<double, 2> liq_part_frac;
  Fal<double, 2> liq_conv_part_frac;
  Fal<double, 2> liq_incloud_mmr;
  Fal<double, 2> liq_mmr;
  Fal<double, 2> liq_inconv_mmr;
  Fal<double, 2> liq_conv_mmr;
  Fal<double, 2> liq_dim;
  Fal<double, 2> liq_conv_dim;
  Fal<double, 1> liq_path;
  Fal<double, 1> liq_conv_path;
  Fal<double, 2> ice_frac;
  Fal<double, 2> ice_conv_frac;
  Fal<double, 2> ice_part_frac;
  Fal<double, 2> ice_conv_part_frac;
  Fal<double, 2> ice_incloud_mmr;
  Fal<double, 2> ice_mmr;
  Fal<double, 2> ice_inconv_mmr;
  Fal<double, 2> ice_conv_mmr;
  Fal<double, 2> ice_dim;
  Fal<double, 2> ice_conv_dim;
  Fal<double, 2> ice_re;
  Fal<double, 2> ice_conv_re;
  Fal<double, 1> ice_path;
  Fal<double, 1> ice_conv_path;
  Fal<double, 1> cloud_top_liq_dim;
  Fal<double, 1> cloud_top_liq_weight;
  Fal<double, 1> cloud_top_warm_liq_dim;
  Fal<double, 1> cloud_top_warm_liq_weight;
  Fal<int, 1> n_subcol_cloud;
  Fal<double, 3> liq_subcol_scaling;
  Fal<double, 3> ice_subcol_scaling;
  Fal<double, 2> cloud_absorptivity;
  Fal<double, 2> cloud_weight_absorptivity;
  Fal<double, 2> cloud_extinction;
  Fal<double, 2> cloud_weight_extinction;
  Fal<double, 2> cloud_thermal_absorptivity;
  double cloud_absorptivity_wavelength = (-1.0);
  Fal<double, 2> cloud_solar_extinction;
  Fal<double, 3> aerosol_optical_depth;
  Fal<double, 3> aerosol_scat_optical_depth;
  Fal<double, 3> aerosol_asymmetry_scat;
};

}  // namespace lfric::physics
