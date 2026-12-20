// socrates_init_mod (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "interfaces/socrates_interface/socrates_init_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "socrates/fio.hpp"
#include "science/physics_schemes/um/modules/cosp_config_mod.hpp"
#include "interfaces/socrates_interface/modules/radiation_config_mod_all.hpp"
#include "interfaces/socrates_interface/modules/radiative_gases_config_mod.hpp"
#include "socrates/modules/rad_pcf.hpp"
#include "interfaces/socrates_interface/modules/socrates_init_mod.hpp"
#include "interfaces/socrates_interface/rad_ccf.hpp"
#include "socrates/socrates_set_spectrum.hpp"

namespace lfric::physics {

namespace {
using socrates_init_mod::n_sw_band;
using socrates_init_mod::n_lw_band;
using socrates_init_mod::sw_n_band_exclude;
using socrates_init_mod::sw_index_exclude;
using socrates_init_mod::lw_n_band_exclude;
using socrates_init_mod::lw_index_exclude;
using socrates_init_mod::sw_wavelength_short;
using socrates_init_mod::sw_wavelength_long;
using socrates_init_mod::sw_weight_blue;
using socrates_init_mod::lw_wavelength_short;
using socrates_init_mod::lw_wavelength_long;
using socrates_init_mod::n_swinc_band;
using socrates_init_mod::n_lwinc_band;
using socrates_init_mod::swinc_n_band_exclude;
using socrates_init_mod::swinc_index_exclude;
using socrates_init_mod::lwinc_n_band_exclude;
using socrates_init_mod::lwinc_index_exclude;
using socrates_init_mod::swinc_wavelength_short;
using socrates_init_mod::swinc_wavelength_long;
using socrates_init_mod::swinc_weight_blue;
using socrates_init_mod::lwinc_wavelength_short;
using socrates_init_mod::lwinc_wavelength_long;
using socrates_init_mod::n_pathway;
using socrates_init_mod::sw_550nm;
using socrates_init_mod::lw_11um;
using socrates_init_mod::i_scatter_method_lw;
using socrates_init_mod::i_scatter_method_lwinc;
using socrates_init_mod::i_cloud_representation;
using socrates_init_mod::i_overlap;
using socrates_init_mod::i_inhom;
using socrates_init_mod::i_inhom_inc;
using socrates_init_mod::i_cloud_entrapment;
using socrates_init_mod::i_drop_re;
using socrates_init_mod::l_orog;
}  // namespace

// socrates_init (socrates_init_mod.f90 lines 67-487)
void socrates_init() {
  using cosp_config_mod::l_cosp;
  using radiation_config_mod_all::spectral_file_sw;
  using radiation_config_mod_all::spectral_file_lw;
  using radiation_config_mod_all::mcica_data_file;
  using radiation_config_mod_all::scatter_method_lw;
  using radiation_config_mod_all::scatter_method_lw_full;
  using radiation_config_mod_all::scatter_method_lw_none;
  using radiation_config_mod_all::scatter_method_lw_approx;
  using radiation_config_mod_all::scatter_method_lw_hybrid;
  using radiation_config_mod_all::scatter_method_lwinc;
  using radiation_config_mod_all::scatter_method_lwinc_full;
  using radiation_config_mod_all::scatter_method_lwinc_none;
  using radiation_config_mod_all::scatter_method_lwinc_approx;
  using radiation_config_mod_all::scatter_method_lwinc_hybrid;
  using radiation_config_mod_all::cloud_representation;
  using radiation_config_mod_all::cloud_representation_no_cloud;
  using radiation_config_mod_all::cloud_representation_liquid_and_ice;
  using radiation_config_mod_all::cloud_representation_combined;
  using radiation_config_mod_all::cloud_representation_conv_strat_liq_ice;
  using radiation_config_mod_all::cloud_representation_split;
  using radiation_config_mod_all::cloud_overlap;
  using radiation_config_mod_all::cloud_overlap_maximum_random;
  using radiation_config_mod_all::cloud_overlap_random;
  using radiation_config_mod_all::cloud_overlap_exponential_random;
  using radiation_config_mod_all::cloud_inhomogeneity;
  using radiation_config_mod_all::cloud_inhomogeneity_homogeneous;
  using radiation_config_mod_all::cloud_inhomogeneity_scaling;
  using radiation_config_mod_all::cloud_inhomogeneity_mcica;
  using radiation_config_mod_all::cloud_inhomogeneity_cairns;
  using radiation_config_mod_all::cloud_inhomogeneity_tripleclouds;
  using radiation_config_mod_all::cloud_entrapment;
  using radiation_config_mod_all::cloud_entrapment_max;
  using radiation_config_mod_all::cloud_entrapment_zero;
  using radiation_config_mod_all::droplet_effective_radius;
  using radiation_config_mod_all::droplet_effective_radius_constant;
  using radiation_config_mod_all::droplet_effective_radius_liu;
  using radiation_config_mod_all::l_inc_radstep;
  using radiation_config_mod_all::spectral_file_swinc;
  using radiation_config_mod_all::spectral_file_lwinc;
  using radiation_config_mod_all::topography;
  using radiation_config_mod_all::topography_flat;
  using radiative_gases_config_mod::cfc11_rad_opt;
  using radiative_gases_config_mod::cfc11_rad_opt_off;
  using radiative_gases_config_mod::cfc113_rad_opt;
  using radiative_gases_config_mod::cfc113_rad_opt_off;
  using radiative_gases_config_mod::cfc12_rad_opt;
  using radiative_gases_config_mod::cfc12_rad_opt_off;
  using radiative_gases_config_mod::ch4_rad_opt;
  using radiative_gases_config_mod::ch4_rad_opt_off;
  using radiative_gases_config_mod::co_rad_opt;
  using radiative_gases_config_mod::co_rad_opt_off;
  using radiative_gases_config_mod::co2_rad_opt;
  using radiative_gases_config_mod::co2_rad_opt_off;
  using radiative_gases_config_mod::cs_rad_opt;
  using radiative_gases_config_mod::cs_rad_opt_off;
  using radiative_gases_config_mod::h2_rad_opt;
  using radiative_gases_config_mod::h2_rad_opt_off;
  using radiative_gases_config_mod::h2o_rad_opt;
  using radiative_gases_config_mod::h2o_rad_opt_off;
  using radiative_gases_config_mod::hcfc22_rad_opt;
  using radiative_gases_config_mod::hcfc22_rad_opt_off;
  using radiative_gases_config_mod::hcn_rad_opt;
  using radiative_gases_config_mod::hcn_rad_opt_off;
  using radiative_gases_config_mod::he_rad_opt;
  using radiative_gases_config_mod::he_rad_opt_off;
  using radiative_gases_config_mod::hfc134a_rad_opt;
  using radiative_gases_config_mod::hfc134a_rad_opt_off;
  using radiative_gases_config_mod::k_rad_opt;
  using radiative_gases_config_mod::k_rad_opt_off;
  using radiative_gases_config_mod::li_rad_opt;
  using radiative_gases_config_mod::li_rad_opt_off;
  using radiative_gases_config_mod::n2_rad_opt;
  using radiative_gases_config_mod::n2_rad_opt_off;
  using radiative_gases_config_mod::n2o_rad_opt;
  using radiative_gases_config_mod::n2o_rad_opt_off;
  using radiative_gases_config_mod::na_rad_opt;
  using radiative_gases_config_mod::na_rad_opt_off;
  using radiative_gases_config_mod::nh3_rad_opt;
  using radiative_gases_config_mod::nh3_rad_opt_off;
  using radiative_gases_config_mod::o2_rad_opt;
  using radiative_gases_config_mod::o2_rad_opt_off;
  using radiative_gases_config_mod::o3_rad_opt;
  using radiative_gases_config_mod::o3_rad_opt_off;
  using radiative_gases_config_mod::rb_rad_opt;
  using radiative_gases_config_mod::rb_rad_opt_off;
  using radiative_gases_config_mod::so2_rad_opt;
  using radiative_gases_config_mod::so2_rad_opt_off;
  using radiative_gases_config_mod::tio_rad_opt;
  using radiative_gases_config_mod::tio_rad_opt_off;
  using radiative_gases_config_mod::vo_rad_opt;
  using radiative_gases_config_mod::vo_rad_opt_off;
  using rad_pcf::ip_scatter_full;
  const auto& ip_scatter_none = rad_pcf::ip_no_scatter_abs;
  using rad_pcf::ip_scatter_approx;
  using rad_pcf::ip_scatter_hybrid;
  const auto& ip_cloud_representation_off = rad_pcf::ip_cloud_off;
  const auto& ip_cloud_representation_ice_water = rad_pcf::ip_cloud_ice_water;
  const auto& ip_cloud_representation_combine_ice_water = rad_pcf::ip_cloud_combine_ice_water;
  const auto& ip_cloud_representation_csiw = rad_pcf::ip_cloud_csiw;
  const auto& ip_cloud_representation_split_ice_water = rad_pcf::ip_cloud_split_ice_water;
  const auto& ip_overlap_max_random = rad_pcf::ip_max_rand;
  const auto& ip_overlap_random = rad_pcf::ip_rand;
  const auto& ip_overlap_exponential_random = rad_pcf::ip_exponential_rand;
  const auto& ip_inhom_homogeneous = rad_pcf::ip_homogeneous;
  const auto& ip_inhom_scaling = rad_pcf::ip_scaling;
  const auto& ip_inhom_mcica = rad_pcf::ip_mcica;
  const auto& ip_inhom_cairns = rad_pcf::ip_cairns;
  const auto& ip_inhom_tripleclouds_2019 = rad_pcf::ip_tripleclouds_2019;
  const auto& ip_cloud_entrapment_max = rad_pcf::ip_max_entrapment;
  const auto& ip_cloud_entrapment_zero = rad_pcf::ip_zero_entrapment;
  const auto& ip_droplet_re_default = rad_pcf::ip_re_default;
  const auto& ip_droplet_re_constant = rad_pcf::ip_re_constant;
  const auto& ip_droplet_re_liu = rad_pcf::ip_re_liu;
  [[maybe_unused]] int i_band = uninit_value<int>();
  [[maybe_unused]] int n_spectral_files = uninit_value<int>();
  [[maybe_unused]] lg l_cfc11 = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_cfc113 = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_cfc12 = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_ch4 = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_co = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_co2 = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_cs = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_h2 = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_h2o = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_hcfc22 = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_hcn = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_he = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_hfc134a = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_k = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_li = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_n2 = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_n2o = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_na = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_nh3 = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_o2 = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_o3 = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_rb = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_so2 = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_tio = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_vo = 1;  // uninitialised logicals are .true. in the reference build
  l_cfc11 = ((cfc11_rad_opt != cfc11_rad_opt_off));
  l_cfc113 = ((cfc113_rad_opt != cfc113_rad_opt_off));
  l_cfc12 = ((cfc12_rad_opt != cfc12_rad_opt_off));
  l_ch4 = ((ch4_rad_opt != ch4_rad_opt_off));
  l_co = ((co_rad_opt != co_rad_opt_off));
  l_co2 = ((co2_rad_opt != co2_rad_opt_off));
  l_cs = ((cs_rad_opt != cs_rad_opt_off));
  l_h2 = ((h2_rad_opt != h2_rad_opt_off));
  l_h2o = ((h2o_rad_opt != h2o_rad_opt_off));
  l_hcfc22 = ((hcfc22_rad_opt != hcfc22_rad_opt_off));
  l_hcn = ((hcn_rad_opt != hcn_rad_opt_off));
  l_he = ((he_rad_opt != he_rad_opt_off));
  l_hfc134a = ((hfc134a_rad_opt != hfc134a_rad_opt_off));
  l_k = ((k_rad_opt != k_rad_opt_off));
  l_li = ((li_rad_opt != li_rad_opt_off));
  l_n2 = ((n2_rad_opt != n2_rad_opt_off));
  l_n2o = ((n2o_rad_opt != n2o_rad_opt_off));
  l_na = ((na_rad_opt != na_rad_opt_off));
  l_nh3 = ((nh3_rad_opt != nh3_rad_opt_off));
  l_o2 = ((o2_rad_opt != o2_rad_opt_off));
  l_o3 = ((o3_rad_opt != o3_rad_opt_off));
  l_rb = ((rb_rad_opt != rb_rad_opt_off));
  l_so2 = ((so2_rad_opt != so2_rad_opt_off));
  l_tio = ((tio_rad_opt != tio_rad_opt_off));
  l_vo = ((vo_rad_opt != vo_rad_opt_off));
  set_socrates_constants();
  if (l_inc_radstep) {
    n_spectral_files = 4;
    set_spectrum(&n_spectral_files, nullptr, tmpaddr(std::string("swinc")), tmpaddr(std::string(spectral_file_swinc)), tmpaddr(static_cast<lg>(l_h2o)), tmpaddr(static_cast<lg>(l_co2)), tmpaddr(static_cast<lg>(l_o3)), tmpaddr(static_cast<lg>(l_n2o)), tmpaddr(static_cast<lg>(l_co)), tmpaddr(static_cast<lg>(l_ch4)), tmpaddr(static_cast<lg>(l_o2)), nullptr, tmpaddr(static_cast<lg>(l_so2)), nullptr, tmpaddr(static_cast<lg>(l_nh3)), nullptr, tmpaddr(static_cast<lg>(l_n2)), tmpaddr(static_cast<lg>(l_cfc11)), tmpaddr(static_cast<lg>(l_cfc12)), tmpaddr(static_cast<lg>(l_cfc113)), tmpaddr(static_cast<lg>(l_hcfc22)), nullptr, tmpaddr(static_cast<lg>(l_hfc134a)), nullptr, tmpaddr(static_cast<lg>(l_tio)), tmpaddr(static_cast<lg>(l_vo)), tmpaddr(static_cast<lg>(l_h2)), tmpaddr(static_cast<lg>(l_he)), nullptr, tmpaddr(static_cast<lg>(l_na)), tmpaddr(static_cast<lg>(l_k)), nullptr, nullptr, tmpaddr(static_cast<lg>(l_li)), tmpaddr(static_cast<lg>(l_rb)), tmpaddr(static_cast<lg>(l_cs)), nullptr, nullptr, tmpaddr(static_cast<lg>(l_hcn)), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr);
    get_spectrum(std::string("swinc"), nullptr, &n_swinc_band, nullptr, &swinc_n_band_exclude, &swinc_index_exclude, nullptr, nullptr, nullptr, &swinc_wavelength_short, &swinc_wavelength_long, &swinc_weight_blue);
    set_spectrum(nullptr, nullptr, tmpaddr(std::string("lwinc")), tmpaddr(std::string(spectral_file_lwinc)), tmpaddr(static_cast<lg>(l_h2o)), tmpaddr(static_cast<lg>(l_co2)), tmpaddr(static_cast<lg>(l_o3)), tmpaddr(static_cast<lg>(l_n2o)), tmpaddr(static_cast<lg>(l_co)), tmpaddr(static_cast<lg>(l_ch4)), tmpaddr(static_cast<lg>(l_o2)), nullptr, tmpaddr(static_cast<lg>(l_so2)), nullptr, tmpaddr(static_cast<lg>(l_nh3)), nullptr, tmpaddr(static_cast<lg>(l_n2)), tmpaddr(static_cast<lg>(l_cfc11)), tmpaddr(static_cast<lg>(l_cfc12)), tmpaddr(static_cast<lg>(l_cfc113)), tmpaddr(static_cast<lg>(l_hcfc22)), nullptr, tmpaddr(static_cast<lg>(l_hfc134a)), nullptr, tmpaddr(static_cast<lg>(l_tio)), tmpaddr(static_cast<lg>(l_vo)), tmpaddr(static_cast<lg>(l_h2)), tmpaddr(static_cast<lg>(l_he)), nullptr, tmpaddr(static_cast<lg>(l_na)), tmpaddr(static_cast<lg>(l_k)), nullptr, nullptr, tmpaddr(static_cast<lg>(l_li)), tmpaddr(static_cast<lg>(l_rb)), tmpaddr(static_cast<lg>(l_cs)), nullptr, nullptr, tmpaddr(static_cast<lg>(l_hcn)), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr);
    get_spectrum(std::string("lwinc"), nullptr, &n_lwinc_band, nullptr, &lwinc_n_band_exclude, &lwinc_index_exclude, nullptr, nullptr, nullptr, &lwinc_wavelength_short, &lwinc_wavelength_long, nullptr);
  }
  set_spectrum(nullptr, nullptr, tmpaddr(std::string("sw")), tmpaddr(std::string(spectral_file_sw)), tmpaddr(static_cast<lg>(l_h2o)), tmpaddr(static_cast<lg>(l_co2)), tmpaddr(static_cast<lg>(l_o3)), tmpaddr(static_cast<lg>(l_n2o)), tmpaddr(static_cast<lg>(l_co)), tmpaddr(static_cast<lg>(l_ch4)), tmpaddr(static_cast<lg>(l_o2)), nullptr, tmpaddr(static_cast<lg>(l_so2)), nullptr, tmpaddr(static_cast<lg>(l_nh3)), nullptr, tmpaddr(static_cast<lg>(l_n2)), tmpaddr(static_cast<lg>(l_cfc11)), tmpaddr(static_cast<lg>(l_cfc12)), tmpaddr(static_cast<lg>(l_cfc113)), tmpaddr(static_cast<lg>(l_hcfc22)), nullptr, tmpaddr(static_cast<lg>(l_hfc134a)), nullptr, tmpaddr(static_cast<lg>(l_tio)), tmpaddr(static_cast<lg>(l_vo)), tmpaddr(static_cast<lg>(l_h2)), tmpaddr(static_cast<lg>(l_he)), nullptr, tmpaddr(static_cast<lg>(l_na)), tmpaddr(static_cast<lg>(l_k)), nullptr, nullptr, tmpaddr(static_cast<lg>(l_li)), tmpaddr(static_cast<lg>(l_rb)), tmpaddr(static_cast<lg>(l_cs)), nullptr, nullptr, tmpaddr(static_cast<lg>(l_hcn)), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr);
  get_spectrum(std::string("sw"), nullptr, &n_sw_band, &n_pathway, &sw_n_band_exclude, &sw_index_exclude, nullptr, nullptr, nullptr, &sw_wavelength_short, &sw_wavelength_long, &sw_weight_blue);
  sw_550nm = get_spectral_band(550.0e-9, tmpaddr(std::string("sw")), nullptr);
  { const int _e1 = n_sw_band;
  for (i_band = 1; i_band <= _e1; ++i_band) {
  } }
  set_spectrum(nullptr, nullptr, tmpaddr(std::string("lw")), tmpaddr(std::string(spectral_file_lw)), tmpaddr(static_cast<lg>(l_h2o)), tmpaddr(static_cast<lg>(l_co2)), tmpaddr(static_cast<lg>(l_o3)), tmpaddr(static_cast<lg>(l_n2o)), tmpaddr(static_cast<lg>(l_co)), tmpaddr(static_cast<lg>(l_ch4)), tmpaddr(static_cast<lg>(l_o2)), nullptr, tmpaddr(static_cast<lg>(l_so2)), nullptr, tmpaddr(static_cast<lg>(l_nh3)), nullptr, tmpaddr(static_cast<lg>(l_n2)), tmpaddr(static_cast<lg>(l_cfc11)), tmpaddr(static_cast<lg>(l_cfc12)), tmpaddr(static_cast<lg>(l_cfc113)), tmpaddr(static_cast<lg>(l_hcfc22)), nullptr, tmpaddr(static_cast<lg>(l_hfc134a)), nullptr, tmpaddr(static_cast<lg>(l_tio)), tmpaddr(static_cast<lg>(l_vo)), tmpaddr(static_cast<lg>(l_h2)), tmpaddr(static_cast<lg>(l_he)), nullptr, tmpaddr(static_cast<lg>(l_na)), tmpaddr(static_cast<lg>(l_k)), nullptr, nullptr, tmpaddr(static_cast<lg>(l_li)), tmpaddr(static_cast<lg>(l_rb)), tmpaddr(static_cast<lg>(l_cs)), nullptr, nullptr, tmpaddr(static_cast<lg>(l_hcn)), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr);
  get_spectrum(std::string("lw"), nullptr, &n_lw_band, nullptr, &lw_n_band_exclude, &lw_index_exclude, nullptr, nullptr, nullptr, &lw_wavelength_short, &lw_wavelength_long, nullptr);
  lw_11um = get_spectral_band(11.0e-6, tmpaddr(std::string("lw")), nullptr);
  { const int _e2 = n_lw_band;
  for (i_band = 1; i_band <= _e2; ++i_band) {
  } }
  if ((((cloud_representation != cloud_representation_no_cloud)) && ((((cloud_inhomogeneity == cloud_inhomogeneity_mcica)) || l_cosp)))) {
    set_mcica(std::string(mcica_data_file), tmpaddr(std::string("sw")), tmpaddr(std::string("lw")));
  }
  { const auto _c3 = scatter_method_lw;
  if (_c3 == scatter_method_lw_full) {
    i_scatter_method_lw = ip_scatter_full;
  }
  else if (_c3 == scatter_method_lw_none) {
    i_scatter_method_lw = ip_scatter_none;
  }
  else if (_c3 == scatter_method_lw_approx) {
    i_scatter_method_lw = ip_scatter_approx;
  }
  else if (_c3 == scatter_method_lw_hybrid) {
    i_scatter_method_lw = ip_scatter_hybrid;
  }
  else {
    i_scatter_method_lw = ip_scatter_full;
  }
  }
  { const auto _c4 = scatter_method_lwinc;
  if (_c4 == scatter_method_lwinc_full) {
    i_scatter_method_lwinc = ip_scatter_full;
  }
  else if (_c4 == scatter_method_lwinc_none) {
    i_scatter_method_lwinc = ip_scatter_none;
  }
  else if (_c4 == scatter_method_lwinc_approx) {
    i_scatter_method_lwinc = ip_scatter_approx;
  }
  else if (_c4 == scatter_method_lwinc_hybrid) {
    i_scatter_method_lwinc = ip_scatter_hybrid;
  }
  else {
    i_scatter_method_lwinc = ip_scatter_full;
  }
  }
  { const auto _c5 = cloud_representation;
  if (_c5 == cloud_representation_no_cloud) {
    i_cloud_representation = ip_cloud_representation_off;
  }
  else if (_c5 == cloud_representation_liquid_and_ice) {
    i_cloud_representation = ip_cloud_representation_ice_water;
  }
  else if (_c5 == cloud_representation_combined) {
    i_cloud_representation = ip_cloud_representation_combine_ice_water;
  }
  else if (_c5 == cloud_representation_conv_strat_liq_ice) {
    i_cloud_representation = ip_cloud_representation_csiw;
  }
  else if (_c5 == cloud_representation_split) {
    i_cloud_representation = ip_cloud_representation_split_ice_water;
  }
  else {
    i_cloud_representation = ip_cloud_representation_off;
  }
  }
  { const auto _c6 = cloud_overlap;
  if (_c6 == cloud_overlap_maximum_random) {
    i_overlap = ip_overlap_max_random;
  }
  else if (_c6 == cloud_overlap_random) {
    i_overlap = ip_overlap_random;
  }
  else if (_c6 == cloud_overlap_exponential_random) {
    i_overlap = ip_overlap_exponential_random;
  }
  else {
    i_overlap = ip_overlap_max_random;
  }
  }
  { const auto _c7 = cloud_inhomogeneity;
  if (_c7 == cloud_inhomogeneity_homogeneous) {
    i_inhom = ip_inhom_homogeneous;
  }
  else if (_c7 == cloud_inhomogeneity_scaling) {
    i_inhom = ip_inhom_scaling;
  }
  else if (_c7 == cloud_inhomogeneity_mcica) {
    i_inhom = ip_inhom_mcica;
  }
  else if (_c7 == cloud_inhomogeneity_cairns) {
    i_inhom = ip_inhom_cairns;
  }
  else if (_c7 == cloud_inhomogeneity_tripleclouds) {
    i_inhom = ip_inhom_tripleclouds_2019;
  }
  else {
    i_inhom = ip_inhom_homogeneous;
  }
  }
  if ((i_inhom == ip_inhom_mcica)) {
    i_inhom_inc = ip_inhom_scaling;
  } else {
    i_inhom_inc = i_inhom;
  }
  { const auto _c8 = cloud_entrapment;
  if (_c8 == cloud_entrapment_max) {
    i_cloud_entrapment = ip_cloud_entrapment_max;
  }
  else if (_c8 == cloud_entrapment_zero) {
    i_cloud_entrapment = ip_cloud_entrapment_zero;
  }
  else {
    i_cloud_entrapment = ip_cloud_entrapment_zero;
  }
  }
  { const auto _c9 = droplet_effective_radius;
  if (_c9 == droplet_effective_radius_constant) {
    i_drop_re = ip_droplet_re_constant;
  }
  else if (_c9 == droplet_effective_radius_liu) {
    i_drop_re = ip_droplet_re_liu;
  }
  else {
    i_drop_re = ip_droplet_re_default;
  }
  }
  if ((topography == topography_flat)) {
    l_orog = false;
  } else {
    l_orog = true;
  }
}

}  // namespace lfric::physics
