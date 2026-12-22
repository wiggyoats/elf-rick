// sw_kernel_mod (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "interfaces/socrates_interface/kernel/sw.hpp"
#include "support/kcap.hpp"
#include "interfaces/socrates_interface/socrates_setup.hpp"

#include <Kokkos_Core.hpp>

#include <cmath>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "socrates/fio.hpp"
#include "interfaces/socrates_interface/modules/radiation_config_mod_all.hpp"
#include "interfaces/socrates_interface/modules/aerosol_config_mod_soc.hpp"
#include "interfaces/jules_interface/modules/jules_control_init_mod.hpp"
#include "interfaces/socrates_interface/modules/socrates_init_mod.hpp"
#include "interfaces/socrates_interface/modules/um_physics_init_mod.hpp"
#include "socrates/modules/rad_pcf.hpp"
#include "interfaces/socrates_interface/modules/gas_calc_all_soc.hpp"
#include "interfaces/socrates_interface/modules/tuning_segments_mod_soc.hpp"
#include "socrates/socrates_runes.hpp"
#include "socrates/rad_device.hpp"
#include "interfaces/socrates_interface/kernel/sw_device_gen.hpp"
#include "socrates/socrates_def_diag.hpp"

namespace lfric::physics {

// sw_code (sw_kernel_mod.f90 lines 292-899)
void sw_code(int nlayers, int n_profile, double* sw_heating_rate_rts_p, double* sw_down_surf_rts_p, double* sw_direct_surf_rts_p, double* sw_down_blue_surf_rts_p, double* sw_direct_blue_surf_rts_p, double* sw_up_surf_rts_p, double* sw_up_toa_rts_p, double* sw_direct_toa_rts_p, double* sw_up_tile_rts_p, double* sw_up_blue_tile_rts_p, double* rho_in_wth_p, double* pressure_in_wth_p, double* temperature_in_wth_p, double* d_mass_p, double* layer_heat_capacity_p, double* cos_zenith_angle_rts_p, double* lit_fraction_rts_p, double* stellar_irradiance_rts_p, double* orographic_correction_rts_p, double* h2o_p, double* co2_p, double* o3_p, double* n2o_p, double* co_p, double* ch4_p, double* o2_p, double* so2_p, double* nh3_p, double* n2_p, double* h2_p, double* he_p, double* hcn_p, double* cs_p, double* potassium_p, double* li_p, double* na_p, double* rb_p, double* tio_p, double* vo_p, double* mcl_p, double* mcf_p, double* n_ice_p, double* conv_frozen_number_p, double* conv_liquid_mmr_p, double* conv_frozen_mmr_p, double* radiative_cloud_fraction_p, double* radiative_conv_fraction_p, double* liquid_fraction_p, double* frozen_fraction_p, double* conv_liquid_fraction_p, double* conv_frozen_fraction_p, double* sigma_ml_p, double* sigma_mi_p, double* cloud_drop_no_conc_p, int* rand_seed_p, int* n_cloud_layer_p, double* tile_fraction_p, double* tile_sw_direct_albedo_p, double* tile_sw_diffuse_albedo_p, double* sulphuric_p, double* aer_mix_ratio_p, double* aer_sw_absorption_p, double* aer_sw_scattering_p, double* aer_sw_asymmetry_p, Fa<double, 1> cloud_top_re_rts_a, Fa<double, 1> cloud_top_weight_rts_a, Fa<double, 1> warm_cloud_top_re_rts_a, Fa<double, 1> warm_cloud_top_weight_rts_a, Fa<double, 1> cloud_extinction_rts_a, Fa<double, 1> cloud_weight_extinction_rts_a, Fa<double, 1> sw_aer_optical_depth_rts_a, Fa<double, 1> sw_direct_rts_a, Fa<double, 1> sw_down_rts_a, Fa<double, 1> sw_up_rts_a, Fa<double, 1> sw_direct_clear_rts_a, Fa<double, 1> sw_down_clear_rts_a, Fa<double, 1> sw_up_clear_rts_a, Fa<double, 1> sw_direct_band_rts_a, Fa<double, 1> sw_down_band_rts_a, Fa<double, 1> sw_up_band_rts_a, Fa<double, 1> sw_direct_clear_band_rts_a, Fa<double, 1> sw_down_clear_band_rts_a, Fa<double, 1> sw_up_clear_band_rts_a, Fa<double, 1> sw_down_clear_surf_rts_a, Fa<double, 1> sw_up_clear_surf_rts_a, Fa<double, 1> sw_up_clear_toa_rts_a, Fa<double, 1> sw_down_clean_surf_rts_a, Fa<double, 1> sw_up_clean_surf_rts_a, Fa<double, 1> sw_up_clean_toa_rts_a, Fa<double, 1> sw_down_clear_clean_surf_rts_a, Fa<double, 1> sw_up_clear_clean_surf_rts_a, Fa<double, 1> sw_up_clear_clean_toa_rts_a, Fa<double, 1> sw_down_uv_surf_rts_a, Fa<double, 1> sw_down_uv_clear_surf_rts_a, Fa<double, 1> sw_direct_uv_surf_rts_a, Fa<double, 1> sw_direct_uv_clear_surf_rts_a, Fa<double, 1> sw_up_uv_surf_rts_a, Fa<double, 1> sw_up_uv_clear_surf_rts_a, Fa<double, 1> photolysis_rates_rts_a, int ndf_wth, int undf_wth, int* map_wth_p, int ndf_2d, int undf_2d, int* map_2d_p, int ndf_tile, int undf_tile, int* map_tile_p, int ndf_rtile, int undf_rtile, int* map_rtile_p, int ndf_mode, int undf_mode, int* map_mode_p, int ndf_rmode, int undf_rmode, int* map_rmode_p, int ndf_flux, int undf_flux, int* map_flux_p, int ndf_bflux, int undf_bflux, int* map_bflux_p, int ndf_ph, int undf_ph, int* map_ph_p) {
  using radiation_config_mod_all::l_rayleigh_sw;
  using radiation_config_mod_all::i_cloud_ice_type_sw;
  using radiation_config_mod_all::i_cloud_liq_type_sw;
  using radiation_config_mod_all::cloud_vertical_decorr;
  using radiation_config_mod_all::constant_droplet_effective_radius;
  using radiation_config_mod_all::liu_aparam;
  using radiation_config_mod_all::liu_bparam;
  using aerosol_config_mod_soc::l_radaer;
  using aerosol_config_mod_soc::sulphuric_strat_climatology;
  using aerosol_config_mod_soc::easyaerosol_sw;
  using jules_control_init_mod::n_surf_tile;
  using socrates_init_mod::n_sw_band;
  using socrates_init_mod::sw_550nm;
  using socrates_init_mod::n_pathway;
  using socrates_init_mod::i_cloud_representation;
  using socrates_init_mod::i_overlap;
  using socrates_init_mod::i_inhom;
  using socrates_init_mod::i_cloud_entrapment;
  using socrates_init_mod::i_drop_re;
  using socrates_init_mod::l_orog;
  using um_physics_init_mod::n_aer_mode_sw;
  using um_physics_init_mod::mode_dimen;
  using um_physics_init_mod::sw_band_mode;
  const auto& ip_source_illuminate = rad_pcf::ip_solar;
  using gas_calc_all_soc::cfc11_mix_ratio_now;
  using gas_calc_all_soc::cfc113_mix_ratio_now;
  using gas_calc_all_soc::cfc12_mix_ratio_now;
  using gas_calc_all_soc::ch4_mix_ratio_now;
  using gas_calc_all_soc::ch4_well_mixed;
  using gas_calc_all_soc::co_mix_ratio_now;
  using gas_calc_all_soc::co_well_mixed;
  using gas_calc_all_soc::co2_mix_ratio_now;
  using gas_calc_all_soc::co2_well_mixed;
  using gas_calc_all_soc::cs_mix_ratio_now;
  using gas_calc_all_soc::cs_well_mixed;
  using gas_calc_all_soc::h2_mix_ratio_now;
  using gas_calc_all_soc::h2_well_mixed;
  using gas_calc_all_soc::h2o_mix_ratio_now;
  using gas_calc_all_soc::h2o_well_mixed;
  using gas_calc_all_soc::hcfc22_mix_ratio_now;
  using gas_calc_all_soc::hcn_mix_ratio_now;
  using gas_calc_all_soc::hcn_well_mixed;
  using gas_calc_all_soc::he_mix_ratio_now;
  using gas_calc_all_soc::he_well_mixed;
  using gas_calc_all_soc::hfc134a_mix_ratio_now;
  using gas_calc_all_soc::k_mix_ratio_now;
  using gas_calc_all_soc::k_well_mixed;
  using gas_calc_all_soc::li_mix_ratio_now;
  using gas_calc_all_soc::li_well_mixed;
  using gas_calc_all_soc::n2_mix_ratio_now;
  using gas_calc_all_soc::n2_well_mixed;
  using gas_calc_all_soc::n2o_mix_ratio_now;
  using gas_calc_all_soc::n2o_well_mixed;
  using gas_calc_all_soc::na_mix_ratio_now;
  using gas_calc_all_soc::na_well_mixed;
  using gas_calc_all_soc::nh3_mix_ratio_now;
  using gas_calc_all_soc::nh3_well_mixed;
  using gas_calc_all_soc::o2_mix_ratio_now;
  using gas_calc_all_soc::o2_well_mixed;
  using gas_calc_all_soc::o3_mix_ratio_now;
  using gas_calc_all_soc::o3_well_mixed;
  using gas_calc_all_soc::rb_mix_ratio_now;
  using gas_calc_all_soc::rb_well_mixed;
  using gas_calc_all_soc::so2_mix_ratio_now;
  using gas_calc_all_soc::so2_well_mixed;
  using gas_calc_all_soc::tio_mix_ratio_now;
  using gas_calc_all_soc::tio_well_mixed;
  using gas_calc_all_soc::vo_mix_ratio_now;
  using gas_calc_all_soc::vo_well_mixed;
  using tuning_segments_mod_soc::sw_seg_limit_size;
  Fa<double, 1> sw_heating_rate_rts(sw_heating_rate_rts_p, 1, undf_wth);
  Fa<double, 1> sw_down_surf_rts(sw_down_surf_rts_p, 1, undf_2d);
  Fa<double, 1> sw_direct_surf_rts(sw_direct_surf_rts_p, 1, undf_2d);
  Fa<double, 1> sw_down_blue_surf_rts(sw_down_blue_surf_rts_p, 1, undf_2d);
  Fa<double, 1> sw_direct_blue_surf_rts(sw_direct_blue_surf_rts_p, 1, undf_2d);
  Fa<double, 1> sw_up_surf_rts(sw_up_surf_rts_p, 1, undf_2d);
  Fa<double, 1> sw_up_toa_rts(sw_up_toa_rts_p, 1, undf_2d);
  Fa<double, 1> sw_direct_toa_rts(sw_direct_toa_rts_p, 1, undf_2d);
  Fa<double, 1> sw_up_tile_rts(sw_up_tile_rts_p, 1, undf_tile);
  Fa<double, 1> sw_up_blue_tile_rts(sw_up_blue_tile_rts_p, 1, undf_tile);
  Fa<double, 1> rho_in_wth(rho_in_wth_p, 1, undf_wth);
  Fa<double, 1> pressure_in_wth(pressure_in_wth_p, 1, undf_wth);
  Fa<double, 1> temperature_in_wth(temperature_in_wth_p, 1, undf_wth);
  Fa<double, 1> d_mass(d_mass_p, 1, undf_wth);
  Fa<double, 1> layer_heat_capacity(layer_heat_capacity_p, 1, undf_wth);
  Fa<double, 1> cos_zenith_angle_rts(cos_zenith_angle_rts_p, 1, undf_2d);
  Fa<double, 1> lit_fraction_rts(lit_fraction_rts_p, 1, undf_2d);
  Fa<double, 1> stellar_irradiance_rts(stellar_irradiance_rts_p, 1, undf_2d);
  Fa<double, 1> orographic_correction_rts(orographic_correction_rts_p, 1, undf_2d);
  Fa<double, 1> h2o(h2o_p, 1, undf_wth);
  Fa<double, 1> co2(co2_p, 1, undf_wth);
  Fa<double, 1> o3(o3_p, 1, undf_wth);
  Fa<double, 1> n2o(n2o_p, 1, undf_wth);
  Fa<double, 1> co(co_p, 1, undf_wth);
  Fa<double, 1> ch4(ch4_p, 1, undf_wth);
  Fa<double, 1> o2(o2_p, 1, undf_wth);
  Fa<double, 1> so2(so2_p, 1, undf_wth);
  Fa<double, 1> nh3(nh3_p, 1, undf_wth);
  Fa<double, 1> n2(n2_p, 1, undf_wth);
  Fa<double, 1> h2(h2_p, 1, undf_wth);
  Fa<double, 1> he(he_p, 1, undf_wth);
  Fa<double, 1> hcn(hcn_p, 1, undf_wth);
  Fa<double, 1> cs(cs_p, 1, undf_wth);
  Fa<double, 1> potassium(potassium_p, 1, undf_wth);
  Fa<double, 1> li(li_p, 1, undf_wth);
  Fa<double, 1> na(na_p, 1, undf_wth);
  Fa<double, 1> rb(rb_p, 1, undf_wth);
  Fa<double, 1> tio(tio_p, 1, undf_wth);
  Fa<double, 1> vo(vo_p, 1, undf_wth);
  Fa<double, 1> mcl(mcl_p, 1, undf_wth);
  Fa<double, 1> mcf(mcf_p, 1, undf_wth);
  Fa<double, 1> n_ice(n_ice_p, 1, undf_wth);
  Fa<double, 1> conv_frozen_number(conv_frozen_number_p, 1, undf_wth);
  Fa<double, 1> conv_liquid_mmr(conv_liquid_mmr_p, 1, undf_wth);
  Fa<double, 1> conv_frozen_mmr(conv_frozen_mmr_p, 1, undf_wth);
  Fa<double, 1> radiative_cloud_fraction(radiative_cloud_fraction_p, 1, undf_wth);
  Fa<double, 1> radiative_conv_fraction(radiative_conv_fraction_p, 1, undf_wth);
  Fa<double, 1> liquid_fraction(liquid_fraction_p, 1, undf_wth);
  Fa<double, 1> frozen_fraction(frozen_fraction_p, 1, undf_wth);
  Fa<double, 1> conv_liquid_fraction(conv_liquid_fraction_p, 1, undf_wth);
  Fa<double, 1> conv_frozen_fraction(conv_frozen_fraction_p, 1, undf_wth);
  Fa<double, 1> sigma_ml(sigma_ml_p, 1, undf_wth);
  Fa<double, 1> sigma_mi(sigma_mi_p, 1, undf_wth);
  Fa<double, 1> cloud_drop_no_conc(cloud_drop_no_conc_p, 1, undf_wth);
  Fa<int, 1> rand_seed(rand_seed_p, 1, undf_2d);
  Fa<int, 1> n_cloud_layer(n_cloud_layer_p, 1, undf_2d);
  Fa<double, 1> tile_fraction(tile_fraction_p, 1, undf_tile);
  Fa<double, 1> tile_sw_direct_albedo(tile_sw_direct_albedo_p, 1, undf_rtile);
  Fa<double, 1> tile_sw_diffuse_albedo(tile_sw_diffuse_albedo_p, 1, undf_rtile);
  Fa<double, 1> sulphuric(sulphuric_p, 1, undf_wth);
  Fa<double, 1> aer_mix_ratio(aer_mix_ratio_p, 1, undf_mode);
  Fa<double, 1> aer_sw_absorption(aer_sw_absorption_p, 1, undf_rmode);
  Fa<double, 1> aer_sw_scattering(aer_sw_scattering_p, 1, undf_rmode);
  Fa<double, 1> aer_sw_asymmetry(aer_sw_asymmetry_p, 1, undf_rmode);
  Fa<double, 1> cloud_top_re_rts = cloud_top_re_rts_a;
  Fa<double, 1> cloud_top_weight_rts = cloud_top_weight_rts_a;
  Fa<double, 1> warm_cloud_top_re_rts = warm_cloud_top_re_rts_a;
  Fa<double, 1> warm_cloud_top_weight_rts = warm_cloud_top_weight_rts_a;
  Fa<double, 1> cloud_extinction_rts = cloud_extinction_rts_a;
  Fa<double, 1> cloud_weight_extinction_rts = cloud_weight_extinction_rts_a;
  Fa<double, 1> sw_aer_optical_depth_rts = sw_aer_optical_depth_rts_a;
  Fa<double, 1> sw_direct_rts = sw_direct_rts_a;
  Fa<double, 1> sw_down_rts = sw_down_rts_a;
  Fa<double, 1> sw_up_rts = sw_up_rts_a;
  Fa<double, 1> sw_direct_clear_rts = sw_direct_clear_rts_a;
  Fa<double, 1> sw_down_clear_rts = sw_down_clear_rts_a;
  Fa<double, 1> sw_up_clear_rts = sw_up_clear_rts_a;
  Fa<double, 1> sw_direct_band_rts = sw_direct_band_rts_a;
  Fa<double, 1> sw_down_band_rts = sw_down_band_rts_a;
  Fa<double, 1> sw_up_band_rts = sw_up_band_rts_a;
  Fa<double, 1> sw_direct_clear_band_rts = sw_direct_clear_band_rts_a;
  Fa<double, 1> sw_down_clear_band_rts = sw_down_clear_band_rts_a;
  Fa<double, 1> sw_up_clear_band_rts = sw_up_clear_band_rts_a;
  Fa<double, 1> sw_down_clear_surf_rts = sw_down_clear_surf_rts_a;
  Fa<double, 1> sw_up_clear_surf_rts = sw_up_clear_surf_rts_a;
  Fa<double, 1> sw_up_clear_toa_rts = sw_up_clear_toa_rts_a;
  Fa<double, 1> sw_down_clean_surf_rts = sw_down_clean_surf_rts_a;
  Fa<double, 1> sw_up_clean_surf_rts = sw_up_clean_surf_rts_a;
  Fa<double, 1> sw_up_clean_toa_rts = sw_up_clean_toa_rts_a;
  Fa<double, 1> sw_down_clear_clean_surf_rts = sw_down_clear_clean_surf_rts_a;
  Fa<double, 1> sw_up_clear_clean_surf_rts = sw_up_clear_clean_surf_rts_a;
  Fa<double, 1> sw_up_clear_clean_toa_rts = sw_up_clear_clean_toa_rts_a;
  Fa<double, 1> sw_down_uv_surf_rts = sw_down_uv_surf_rts_a;
  Fa<double, 1> sw_down_uv_clear_surf_rts = sw_down_uv_clear_surf_rts_a;
  Fa<double, 1> sw_direct_uv_surf_rts = sw_direct_uv_surf_rts_a;
  Fa<double, 1> sw_direct_uv_clear_surf_rts = sw_direct_uv_clear_surf_rts_a;
  Fa<double, 1> sw_up_uv_surf_rts = sw_up_uv_surf_rts_a;
  Fa<double, 1> sw_up_uv_clear_surf_rts = sw_up_uv_clear_surf_rts_a;
  Fa<double, 1> photolysis_rates_rts = photolysis_rates_rts_a;
  Fa<int, 2> map_wth(map_wth_p, 1, ndf_wth, 1, n_profile);
  Fa<int, 2> map_2d(map_2d_p, 1, ndf_2d, 1, n_profile);
  Fa<int, 2> map_tile(map_tile_p, 1, ndf_tile, 1, n_profile);
  Fa<int, 2> map_rtile(map_rtile_p, 1, ndf_rtile, 1, n_profile);
  Fa<int, 2> map_mode(map_mode_p, 1, ndf_mode, 1, n_profile);
  Fa<int, 2> map_rmode(map_rmode_p, 1, ndf_rmode, 1, n_profile);
  Fa<int, 2> map_flux(map_flux_p, 1, ndf_flux, 1, n_profile);
  Fa<int, 2> map_bflux(map_bflux_p, 1, ndf_bflux, 1, n_profile);
  Fa<int, 2> map_ph(map_ph_p, 1, ndf_ph, 1, n_profile);
  [[maybe_unused]] int n_profile_list = uninit_value<int>();
  [[maybe_unused]] int n_profile_list_seg = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> unlit_list;
  [[maybe_unused]] Fal<int, 1> profile_list;
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] int wth_0 = uninit_value<int>();
  [[maybe_unused]] int wth_1 = uninit_value<int>();
  [[maybe_unused]] int wth_last = uninit_value<int>();
  [[maybe_unused]] int tile_1 = uninit_value<int>();
  [[maybe_unused]] int tile_last = uninit_value<int>();
  [[maybe_unused]] int rtile_1 = uninit_value<int>();
  [[maybe_unused]] int rtile_last = uninit_value<int>();
  [[maybe_unused]] int mode_1 = uninit_value<int>();
  [[maybe_unused]] int mode_last = uninit_value<int>();
  [[maybe_unused]] int rmode_1 = uninit_value<int>();
  [[maybe_unused]] int rmode_last = uninit_value<int>();
  [[maybe_unused]] int flux_0 = uninit_value<int>();
  [[maybe_unused]] int flux_last = uninit_value<int>();
  [[maybe_unused]] int bflux_0 = uninit_value<int>();
  [[maybe_unused]] int bflux_last = uninit_value<int>();
  [[maybe_unused]] int ph_0 = uninit_value<int>();
  [[maybe_unused]] int ph_last = uninit_value<int>();
  [[maybe_unused]] int twod_1 = uninit_value<int>();
  [[maybe_unused]] int twod_last = uninit_value<int>();
  strdiag sw_diag;
  [[maybe_unused]] lg l_aerosol_mode = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] int max_threads = uninit_value<int>();
  [[maybe_unused]] int soc_sw_block = uninit_value<int>();
  [[maybe_unused]] int seg_start = uninit_value<int>();
  [[maybe_unused]] int seg_end = uninit_value<int>();
  [[maybe_unused]] int ncols_per_thread = uninit_value<int>();
  [[maybe_unused]] int nblocks = uninit_value<int>();
  wth_0 = map_wth(1, 1);
  wth_1 = (map_wth(1, 1) + 1);
  wth_last = ((map_wth(1, 1) + (n_profile * ((nlayers + 1)))) - 1);
  tile_1 = map_tile(1, 1);
  tile_last = ((map_tile(1, 1) + (n_profile * n_surf_tile)) - 1);
  rtile_1 = map_rtile(1, 1);
  rtile_last = ((map_rtile(1, 1) + ((n_profile * n_sw_band) * n_surf_tile)) - 1);
  mode_1 = (map_mode(1, 1) + 1);
  mode_last = ((map_mode(1, 1) + ((n_profile * ((nlayers + 1))) * mode_dimen)) - 1);
  rmode_1 = (map_rmode(1, 1) + 1);
  rmode_last = ((map_rmode(1, 1) + ((n_profile * ((nlayers + 1))) * sw_band_mode)) - 1);
  flux_0 = map_flux(1, 1);
  flux_last = ((map_flux(1, 1) + (n_profile * ((nlayers + 1)))) - 1);
  bflux_0 = map_bflux(1, 1);
  bflux_last = ((map_bflux(1, 1) + ((n_profile * n_sw_band) * ((nlayers + 1)))) - 1);
  ph_0 = map_ph(1, 1);
  ph_last = ((map_ph(1, 1) + ((n_profile * n_pathway) * ((nlayers + 1)))) - 1);
  twod_1 = map_2d(1, 1);
  twod_last = ((map_2d(1, 1) + n_profile) - 1);
  {
    const auto _v8 = fview(lit_fraction_rts.sec<1>(RG(twod_1, twod_last, 1)));
    std::vector<int> _pk;
    for (int _i1 = 1; _i1 <= _v8.ext[0]; ++_i1) if ((_v8.at(_i1) <= 0.0)) _pk.push_back(_i1);
    unlit_list.allocate(1, int(_pk.size()));
    for (std::size_t _q = 0; _q < _pk.size(); ++_q) unlit_list(int(_q) + 1) = _pk[_q];
  }
  sw_diag.heating_rate.point(Fa<double, 2>(sw_heating_rate_rts.sec<1>(RG(wth_0, wth_last, 1)).p, 0, nlayers, 1, n_profile));
  {
    for (int _i9 = sw_diag.heating_rate.lbound(1); _i9 <= sw_diag.heating_rate.ubound(1); ++_i9)
      for (int _i10 = 1; _i10 <= unlit_list.ext[0]; ++_i10)
        sw_diag.heating_rate(_i9, unlit_list.at(_i10)) = 0.0;
  }
  sw_diag.flux_up_tile.point(Fa<double, 2>(sw_up_tile_rts.sec<1>(RG(tile_1, tile_last, 1)).p, 1, n_surf_tile, 1, n_profile));
  {
    for (int _i11 = sw_diag.flux_up_tile.lbound(1); _i11 <= sw_diag.flux_up_tile.ubound(1); ++_i11)
      for (int _i12 = 1; _i12 <= unlit_list.ext[0]; ++_i12)
        sw_diag.flux_up_tile(_i11, unlit_list.at(_i12)) = 0.0;
  }
  sw_diag.flux_up_blue_tile.point(Fa<double, 2>(sw_up_blue_tile_rts.sec<1>(RG(tile_1, tile_last, 1)).p, 1, n_surf_tile, 1, n_profile));
  {
    for (int _i13 = sw_diag.flux_up_blue_tile.lbound(1); _i13 <= sw_diag.flux_up_blue_tile.ubound(1); ++_i13)
      for (int _i14 = 1; _i14 <= unlit_list.ext[0]; ++_i14)
        sw_diag.flux_up_blue_tile(_i13, unlit_list.at(_i14)) = 0.0;
  }
  sw_diag.flux_direct_blue_surf.point(Fa<double, 1>(sw_direct_blue_surf_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
  {
    for (int _i15 = 1; _i15 <= unlit_list.ext[0]; ++_i15)
      sw_diag.flux_direct_blue_surf(unlit_list.at(_i15)) = 0.0;
  }
  sw_diag.flux_down_blue_surf.point(Fa<double, 1>(sw_down_blue_surf_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
  {
    for (int _i16 = 1; _i16 <= unlit_list.ext[0]; ++_i16)
      sw_diag.flux_down_blue_surf(unlit_list.at(_i16)) = 0.0;
  }
  sw_diag.flux_down_surf.point(Fa<double, 1>(sw_down_surf_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
  {
    for (int _i17 = 1; _i17 <= unlit_list.ext[0]; ++_i17)
      sw_diag.flux_down_surf(unlit_list.at(_i17)) = 0.0;
  }
  sw_diag.flux_up_surf.point(Fa<double, 1>(sw_up_surf_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
  {
    for (int _i18 = 1; _i18 <= unlit_list.ext[0]; ++_i18)
      sw_diag.flux_up_surf(unlit_list.at(_i18)) = 0.0;
  }
  sw_diag.flux_direct_surf.point(Fa<double, 1>(sw_direct_surf_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
  {
    for (int _i19 = 1; _i19 <= unlit_list.ext[0]; ++_i19)
      sw_diag.flux_direct_surf(unlit_list.at(_i19)) = 0.0;
  }
  sw_diag.flux_up_toa.point(Fa<double, 1>(sw_up_toa_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
  {
    for (int _i20 = 1; _i20 <= unlit_list.ext[0]; ++_i20)
      sw_diag.flux_up_toa(unlit_list.at(_i20)) = 0.0;
  }
  sw_diag.flux_direct_toa.point(Fa<double, 1>(sw_direct_toa_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
  {
    for (int _i21 = 1; _i21 <= unlit_list.ext[0]; ++_i21)
      sw_diag.flux_direct_toa(unlit_list.at(_i21)) = 0.0;
  }
  if ((!(sw_direct_rts.p == nullptr))) {
    sw_diag.flux_direct.point(Fa<double, 2>(sw_direct_rts.sec<1>(RG(flux_0, flux_last, 1)).p, 0, nlayers, 1, n_profile));
    for (int _i101 = 1; _i101 <= unlit_list.ext[0]; ++_i101)
      for (int _k = 0; _k <= nlayers; ++_k) sw_diag.flux_direct(_k, unlit_list.at(_i101)) = 0.0;
  }
  if ((!(sw_down_rts.p == nullptr))) {
    sw_diag.flux_down.point(Fa<double, 2>(sw_down_rts.sec<1>(RG(flux_0, flux_last, 1)).p, 0, nlayers, 1, n_profile));
    for (int _i102 = 1; _i102 <= unlit_list.ext[0]; ++_i102)
      for (int _k = 0; _k <= nlayers; ++_k) sw_diag.flux_down(_k, unlit_list.at(_i102)) = 0.0;
  }
  if ((!(sw_up_rts.p == nullptr))) {
    sw_diag.flux_up.point(Fa<double, 2>(sw_up_rts.sec<1>(RG(flux_0, flux_last, 1)).p, 0, nlayers, 1, n_profile));
    for (int _i103 = 1; _i103 <= unlit_list.ext[0]; ++_i103)
      for (int _k = 0; _k <= nlayers; ++_k) sw_diag.flux_up(_k, unlit_list.at(_i103)) = 0.0;
  }
  if ((!(sw_direct_clear_rts.p == nullptr))) {
    sw_diag.flux_direct_clear.point(Fa<double, 2>(sw_direct_clear_rts.sec<1>(RG(flux_0, flux_last, 1)).p, 0, nlayers, 1, n_profile));
    for (int _i104 = 1; _i104 <= unlit_list.ext[0]; ++_i104)
      for (int _k = 0; _k <= nlayers; ++_k) sw_diag.flux_direct_clear(_k, unlit_list.at(_i104)) = 0.0;
  }
  if ((!(sw_down_clear_rts.p == nullptr))) {
    sw_diag.flux_down_clear.point(Fa<double, 2>(sw_down_clear_rts.sec<1>(RG(flux_0, flux_last, 1)).p, 0, nlayers, 1, n_profile));
    for (int _i105 = 1; _i105 <= unlit_list.ext[0]; ++_i105)
      for (int _k = 0; _k <= nlayers; ++_k) sw_diag.flux_down_clear(_k, unlit_list.at(_i105)) = 0.0;
  }
  if ((!(sw_up_clear_rts.p == nullptr))) {
    sw_diag.flux_up_clear.point(Fa<double, 2>(sw_up_clear_rts.sec<1>(RG(flux_0, flux_last, 1)).p, 0, nlayers, 1, n_profile));
    for (int _i106 = 1; _i106 <= unlit_list.ext[0]; ++_i106)
      for (int _k = 0; _k <= nlayers; ++_k) sw_diag.flux_up_clear(_k, unlit_list.at(_i106)) = 0.0;
  }
  if ((!(sw_direct_band_rts.p == nullptr))) {
    sw_diag.flux_direct_band.point(Fa<double, 3>(sw_direct_band_rts.sec<1>(RG(bflux_0, bflux_last, 1)).p, 0, nlayers, 1, n_sw_band, 1, n_profile));
    for (int _i107 = 1; _i107 <= unlit_list.ext[0]; ++_i107)
      for (int _b = 1; _b <= n_sw_band; ++_b)
        for (int _k = 0; _k <= nlayers; ++_k) sw_diag.flux_direct_band(_k, _b, unlit_list.at(_i107)) = 0.0;
  }
  if ((!(sw_down_band_rts.p == nullptr))) {
    sw_diag.flux_down_band.point(Fa<double, 3>(sw_down_band_rts.sec<1>(RG(bflux_0, bflux_last, 1)).p, 0, nlayers, 1, n_sw_band, 1, n_profile));
    for (int _i108 = 1; _i108 <= unlit_list.ext[0]; ++_i108)
      for (int _b = 1; _b <= n_sw_band; ++_b)
        for (int _k = 0; _k <= nlayers; ++_k) sw_diag.flux_down_band(_k, _b, unlit_list.at(_i108)) = 0.0;
  }
  if ((!(sw_up_band_rts.p == nullptr))) {
    sw_diag.flux_up_band.point(Fa<double, 3>(sw_up_band_rts.sec<1>(RG(bflux_0, bflux_last, 1)).p, 0, nlayers, 1, n_sw_band, 1, n_profile));
    for (int _i109 = 1; _i109 <= unlit_list.ext[0]; ++_i109)
      for (int _b = 1; _b <= n_sw_band; ++_b)
        for (int _k = 0; _k <= nlayers; ++_k) sw_diag.flux_up_band(_k, _b, unlit_list.at(_i109)) = 0.0;
  }
  if ((!(sw_direct_clear_band_rts.p == nullptr))) {
    sw_diag.flux_direct_clear_band.point(Fa<double, 3>(sw_direct_clear_band_rts.sec<1>(RG(bflux_0, bflux_last, 1)).p, 0, nlayers, 1, n_sw_band, 1, n_profile));
    for (int _i110 = 1; _i110 <= unlit_list.ext[0]; ++_i110)
      for (int _b = 1; _b <= n_sw_band; ++_b)
        for (int _k = 0; _k <= nlayers; ++_k) sw_diag.flux_direct_clear_band(_k, _b, unlit_list.at(_i110)) = 0.0;
  }
  if ((!(sw_down_clear_band_rts.p == nullptr))) {
    sw_diag.flux_down_clear_band.point(Fa<double, 3>(sw_down_clear_band_rts.sec<1>(RG(bflux_0, bflux_last, 1)).p, 0, nlayers, 1, n_sw_band, 1, n_profile));
    for (int _i111 = 1; _i111 <= unlit_list.ext[0]; ++_i111)
      for (int _b = 1; _b <= n_sw_band; ++_b)
        for (int _k = 0; _k <= nlayers; ++_k) sw_diag.flux_down_clear_band(_k, _b, unlit_list.at(_i111)) = 0.0;
  }
  if ((!(sw_up_clear_band_rts.p == nullptr))) {
    sw_diag.flux_up_clear_band.point(Fa<double, 3>(sw_up_clear_band_rts.sec<1>(RG(bflux_0, bflux_last, 1)).p, 0, nlayers, 1, n_sw_band, 1, n_profile));
    for (int _i112 = 1; _i112 <= unlit_list.ext[0]; ++_i112)
      for (int _b = 1; _b <= n_sw_band; ++_b)
        for (int _k = 0; _k <= nlayers; ++_k) sw_diag.flux_up_clear_band(_k, _b, unlit_list.at(_i112)) = 0.0;
  }
  if ((!(sw_down_clear_surf_rts.p == nullptr))) {
    sw_diag.flux_down_clear_surf.point(Fa<double, 1>(sw_down_clear_surf_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
    for (int _i113 = 1; _i113 <= unlit_list.ext[0]; ++_i113)
      sw_diag.flux_down_clear_surf(unlit_list.at(_i113)) = 0.0;
  }
  if ((!(sw_up_clear_surf_rts.p == nullptr))) {
    sw_diag.flux_up_clear_surf.point(Fa<double, 1>(sw_up_clear_surf_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
    {
      for (int _i22 = 1; _i22 <= unlit_list.ext[0]; ++_i22)
        sw_diag.flux_up_clear_surf(unlit_list.at(_i22)) = 0.0;
    }
  }
  if ((!(sw_up_clear_toa_rts.p == nullptr))) {
    sw_diag.flux_up_clear_toa.point(Fa<double, 1>(sw_up_clear_toa_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
    {
      for (int _i23 = 1; _i23 <= unlit_list.ext[0]; ++_i23)
        sw_diag.flux_up_clear_toa(unlit_list.at(_i23)) = 0.0;
    }
  }
  if ((!(sw_down_clean_surf_rts.p == nullptr))) {
    sw_diag.flux_down_clean_surf.point(Fa<double, 1>(sw_down_clean_surf_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
    for (int _i116 = 1; _i116 <= unlit_list.ext[0]; ++_i116)
      sw_diag.flux_down_clean_surf(unlit_list.at(_i116)) = 0.0;
  }
  if ((!(sw_up_clean_surf_rts.p == nullptr))) {
    sw_diag.flux_up_clean_surf.point(Fa<double, 1>(sw_up_clean_surf_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
    for (int _i117 = 1; _i117 <= unlit_list.ext[0]; ++_i117)
      sw_diag.flux_up_clean_surf(unlit_list.at(_i117)) = 0.0;
  }
  if ((!(sw_up_clean_toa_rts.p == nullptr))) {
    sw_diag.flux_up_clean_toa.point(Fa<double, 1>(sw_up_clean_toa_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
    for (int _i118 = 1; _i118 <= unlit_list.ext[0]; ++_i118)
      sw_diag.flux_up_clean_toa(unlit_list.at(_i118)) = 0.0;
  }
  if ((!(sw_down_clear_clean_surf_rts.p == nullptr))) {
    sw_diag.flux_down_clear_clean_surf.point(Fa<double, 1>(sw_down_clear_clean_surf_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
    for (int _i119 = 1; _i119 <= unlit_list.ext[0]; ++_i119)
      sw_diag.flux_down_clear_clean_surf(unlit_list.at(_i119)) = 0.0;
  }
  if ((!(sw_up_clear_clean_surf_rts.p == nullptr))) {
    sw_diag.flux_up_clear_clean_surf.point(Fa<double, 1>(sw_up_clear_clean_surf_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
    for (int _i120 = 1; _i120 <= unlit_list.ext[0]; ++_i120)
      sw_diag.flux_up_clear_clean_surf(unlit_list.at(_i120)) = 0.0;
  }
  if ((!(sw_up_clear_clean_toa_rts.p == nullptr))) {
    sw_diag.flux_up_clear_clean_toa.point(Fa<double, 1>(sw_up_clear_clean_toa_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
    for (int _i121 = 1; _i121 <= unlit_list.ext[0]; ++_i121)
      sw_diag.flux_up_clear_clean_toa(unlit_list.at(_i121)) = 0.0;
  }
  if ((!(sw_down_uv_surf_rts.p == nullptr))) {
    sw_diag.flux_down_uv_surf.point(Fa<double, 1>(sw_down_uv_surf_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
    for (int _i122 = 1; _i122 <= unlit_list.ext[0]; ++_i122)
      sw_diag.flux_down_uv_surf(unlit_list.at(_i122)) = 0.0;
  }
  if ((!(sw_down_uv_clear_surf_rts.p == nullptr))) {
    sw_diag.flux_down_uv_clear_surf.point(Fa<double, 1>(sw_down_uv_clear_surf_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
    for (int _i123 = 1; _i123 <= unlit_list.ext[0]; ++_i123)
      sw_diag.flux_down_uv_clear_surf(unlit_list.at(_i123)) = 0.0;
  }
  if ((!(sw_direct_uv_surf_rts.p == nullptr))) {
    sw_diag.flux_direct_uv_surf.point(Fa<double, 1>(sw_direct_uv_surf_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
    for (int _i124 = 1; _i124 <= unlit_list.ext[0]; ++_i124)
      sw_diag.flux_direct_uv_surf(unlit_list.at(_i124)) = 0.0;
  }
  if ((!(sw_direct_uv_clear_surf_rts.p == nullptr))) {
    sw_diag.flux_direct_uv_clear_surf.point(Fa<double, 1>(sw_direct_uv_clear_surf_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
    for (int _i125 = 1; _i125 <= unlit_list.ext[0]; ++_i125)
      sw_diag.flux_direct_uv_clear_surf(unlit_list.at(_i125)) = 0.0;
  }
  if ((!(sw_up_uv_surf_rts.p == nullptr))) {
    sw_diag.flux_up_uv_surf.point(Fa<double, 1>(sw_up_uv_surf_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
    for (int _i126 = 1; _i126 <= unlit_list.ext[0]; ++_i126)
      sw_diag.flux_up_uv_surf(unlit_list.at(_i126)) = 0.0;
  }
  if ((!(sw_up_uv_clear_surf_rts.p == nullptr))) {
    sw_diag.flux_up_uv_clear_surf.point(Fa<double, 1>(sw_up_uv_clear_surf_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
    for (int _i127 = 1; _i127 <= unlit_list.ext[0]; ++_i127)
      sw_diag.flux_up_uv_clear_surf(unlit_list.at(_i127)) = 0.0;
  }
  if (((!(cloud_top_re_rts.p == nullptr)) && (!(cloud_top_weight_rts.p == nullptr)))) {
    sw_diag.cloud_top_liq_dim.point(Fa<double, 1>(cloud_top_re_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
    for (int _i128 = 1; _i128 <= unlit_list.ext[0]; ++_i128)
      sw_diag.cloud_top_liq_dim(unlit_list.at(_i128)) = 0.0;
    sw_diag.cloud_top_liq_weight.point(Fa<double, 1>(cloud_top_weight_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
    for (int _i129 = 1; _i129 <= unlit_list.ext[0]; ++_i129)
      sw_diag.cloud_top_liq_weight(unlit_list.at(_i129)) = 0.0;
  }
  if (((!(warm_cloud_top_re_rts.p == nullptr)) && (!(warm_cloud_top_weight_rts.p == nullptr)))) {
    sw_diag.cloud_top_warm_liq_dim.point(Fa<double, 1>(warm_cloud_top_re_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
    for (int _i130 = 1; _i130 <= unlit_list.ext[0]; ++_i130)
      sw_diag.cloud_top_warm_liq_dim(unlit_list.at(_i130)) = 0.0;
    sw_diag.cloud_top_warm_liq_weight.point(Fa<double, 1>(warm_cloud_top_weight_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
    for (int _i131 = 1; _i131 <= unlit_list.ext[0]; ++_i131)
      sw_diag.cloud_top_warm_liq_weight(unlit_list.at(_i131)) = 0.0;
  }
  if ((!(cloud_extinction_rts.p == nullptr))) {
    sw_diag.cloud_extinction.point(Fa<double, 2>(cloud_extinction_rts.sec<1>(RG(wth_0, wth_last, 1)).p, 0, nlayers, 1, n_profile));
    for (int _i132 = 1; _i132 <= unlit_list.ext[0]; ++_i132)
      for (int _k = 0; _k <= nlayers; ++_k) sw_diag.cloud_extinction(_k, unlit_list.at(_i132)) = 0.0;
  }
  if ((!(cloud_weight_extinction_rts.p == nullptr))) {
    sw_diag.cloud_weight_extinction.point(Fa<double, 2>(cloud_weight_extinction_rts.sec<1>(RG(wth_0, wth_last, 1)).p, 0, nlayers, 1, n_profile));
    for (int _i133 = 1; _i133 <= unlit_list.ext[0]; ++_i133)
      for (int _k = 0; _k <= nlayers; ++_k) sw_diag.cloud_weight_extinction(_k, unlit_list.at(_i133)) = 0.0;
  }
  if ((!(photolysis_rates_rts.p == nullptr))) {
    throw std::runtime_error("sw_code: lines 714-716 not ported (not run in the reference cases)");
  }
  if ((!(sw_aer_optical_depth_rts.p == nullptr))) {
    sw_diag.aerosol_optical_depth.point(Fa<double, 3>(sw_aer_optical_depth_rts.sec<1>(RG(wth_0, wth_last, 1)).p, 0, nlayers, sw_550nm, sw_550nm, 1, n_profile));
    for (int _i134 = 1; _i134 <= unlit_list.ext[0]; ++_i134)
      for (int _b = sw_550nm; _b <= sw_550nm; ++_b)
        for (int _k = 0; _k <= nlayers; ++_k) sw_diag.aerosol_optical_depth(_k, _b, unlit_list.at(_i134)) = 0.0;
  }
  if ((l_radaer || easyaerosol_sw)) {
    l_aerosol_mode = true;  // lines 728-728
  } else {
    l_aerosol_mode = false;
  }
  // the opt-in device path (LFRIC_RAD_DEVICE, socrates/rad_device.hpp): the same columns through the same steps, together
  if (rad_dev::enabled(i_cloud_representation, i_inhom)) {
    const auto lit = fview(lit_fraction_rts.sec<1>(RG(twod_1, twod_last, 1)));
    std::vector<rad_dev::Segment> segments =
        rad_dev::make_segments(n_cloud_layer.sec<1>(RG(twod_1, twod_last, 1)), nlayers, [&](const int l) { return lit.at(l) > 0.0; });
    rad_dev::run(segments, [&](rad_dev::Segment& segment, rad_dev::RunesDev& state) {
      int& k = segment.n_cloud_layer;
      const Fal<int, 1>& profile_list = segment.profile_list;
      const int seg_start = 1, seg_end = profile_list.ext[0], n_profile_list_seg = seg_end;
      state.begin(LFRIC_SW_RUNES_ARGS);
    });
    return;
  }
  // (!$ max_threads = omp_get_max_threads(): the host threads)
  max_threads = Kokkos::DefaultHostExecutionSpace().concurrency();
  { const int _e24 = nlayers;
  for (k = 0; k <= _e24; ++k) {
    {
      const auto _v32 = fview(lit_fraction_rts.sec<1>(RG(twod_1, twod_last, 1)));
      const auto _v33 = fview(n_cloud_layer.sec<1>(RG(twod_1, twod_last, 1)));
      std::vector<int> _pk;
      for (int _i25 = 1; _i25 <= _v32.ext[0]; ++_i25) if (((_v32.at(_i25) > 0.0) && (_v33.at(_i25) == k))) _pk.push_back(_i25);
      profile_list.allocate(1, int(_pk.size()));
      for (std::size_t _q = 0; _q < _pk.size(); ++_q) profile_list(int(_q) + 1) = _pk[_q];
    }
    n_profile_list = fsize(profile_list);
    if ((n_profile_list > 0)) {
      ncols_per_thread = static_cast<int>(std::ceil((static_cast<double>(n_profile_list) / static_cast<double>(max_threads))));
      nblocks = (static_cast<int>(std::ceil((static_cast<double>(ncols_per_thread) / static_cast<double>(sw_seg_limit_size)))) * max_threads);
      soc_sw_block = static_cast<int>(std::ceil((static_cast<double>(n_profile_list) / static_cast<double>(nblocks))));
      { const int _e34 = n_profile_list; const int _s35 = soc_sw_block;
      // the segments in parallel ($OMP do SCHEDULE(STATIC); seg_start, seg_end and n_profile_list_seg private)
      std::vector<int> seg_starts;
      for (ll = 1; _s35 > 0 ? ll <= _e34 : ll >= _e34; ll += _s35) seg_starts.push_back(ll);
      Kokkos::parallel_for("sw_segments", Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(0, int(seg_starts.size())),
                           [&](const int iseg) {
        int seg_start, seg_end, n_profile_list_seg;
        seg_start = seg_starts[iseg];
        if (((((seg_start + soc_sw_block)) - 1) >= n_profile_list)) {
          seg_end = n_profile_list;
          n_profile_list_seg = (((seg_end - seg_start)) + 1);
        } else {
          seg_end = (((seg_start + soc_sw_block)) - 1);
          n_profile_list_seg = soc_sw_block;
        }
        runes(n_profile_list_seg, nlayers, sw_diag, nullptr, tmpaddr(std::string("sw")), nullptr, profile_list.sec<1>(RG(seg_start, seg_end, 1)), tmpaddr(static_cast<int>((nlayers + 1))), nullptr, &k, tmpaddr(static_cast<int>(n_aer_mode_sw)), nullptr, tmpaddr(static_cast<int>(n_surf_tile)), nullptr, Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), pressure_in_wth.sec<1>(RG(wth_1, wth_last, 1)), temperature_in_wth.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), d_mass.sec<1>(RG(wth_1, wth_last, 1)), rho_in_wth.sec<1>(RG(wth_1, wth_last, 1)), h2o.sec<1>(RG(wth_1, wth_last, 1)), co2.sec<1>(RG(wth_1, wth_last, 1)), o3.sec<1>(RG(wth_1, wth_last, 1)), n2o.sec<1>(RG(wth_1, wth_last, 1)), co.sec<1>(RG(wth_1, wth_last, 1)), ch4.sec<1>(RG(wth_1, wth_last, 1)), o2.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), so2.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), nh3.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), n2.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), tio.sec<1>(RG(wth_1, wth_last, 1)), vo.sec<1>(RG(wth_1, wth_last, 1)), h2.sec<1>(RG(wth_1, wth_last, 1)), he.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), na.sec<1>(RG(wth_1, wth_last, 1)), potassium.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), li.sec<1>(RG(wth_1, wth_last, 1)), rb.sec<1>(RG(wth_1, wth_last, 1)), cs.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), hcn.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), tmpaddr(static_cast<double>(h2o_mix_ratio_now)), tmpaddr(static_cast<double>(co2_mix_ratio_now)), tmpaddr(static_cast<double>(o3_mix_ratio_now)), tmpaddr(static_cast<double>(n2o_mix_ratio_now)), tmpaddr(static_cast<double>(co_mix_ratio_now)), tmpaddr(static_cast<double>(ch4_mix_ratio_now)), tmpaddr(static_cast<double>(o2_mix_ratio_now)), nullptr, tmpaddr(static_cast<double>(so2_mix_ratio_now)), nullptr, tmpaddr(static_cast<double>(nh3_mix_ratio_now)), nullptr, tmpaddr(static_cast<double>(n2_mix_ratio_now)), tmpaddr(static_cast<double>(cfc11_mix_ratio_now)), tmpaddr(static_cast<double>(cfc12_mix_ratio_now)), tmpaddr(static_cast<double>(cfc113_mix_ratio_now)), tmpaddr(static_cast<double>(hcfc22_mix_ratio_now)), nullptr, tmpaddr(static_cast<double>(hfc134a_mix_ratio_now)), nullptr, tmpaddr(static_cast<double>(tio_mix_ratio_now)), tmpaddr(static_cast<double>(vo_mix_ratio_now)), tmpaddr(static_cast<double>(h2_mix_ratio_now)), tmpaddr(static_cast<double>(he_mix_ratio_now)), nullptr, tmpaddr(static_cast<double>(na_mix_ratio_now)), tmpaddr(static_cast<double>(k_mix_ratio_now)), nullptr, nullptr, tmpaddr(static_cast<double>(li_mix_ratio_now)), tmpaddr(static_cast<double>(rb_mix_ratio_now)), tmpaddr(static_cast<double>(cs_mix_ratio_now)), nullptr, nullptr, tmpaddr(static_cast<double>(hcn_mix_ratio_now)), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, tmpaddr(static_cast<lg>(h2o_well_mixed)), tmpaddr(static_cast<lg>(co2_well_mixed)), tmpaddr(static_cast<lg>(o3_well_mixed)), tmpaddr(static_cast<lg>(n2o_well_mixed)), tmpaddr(static_cast<lg>(co_well_mixed)), tmpaddr(static_cast<lg>(ch4_well_mixed)), tmpaddr(static_cast<lg>(o2_well_mixed)), nullptr, tmpaddr(static_cast<lg>(so2_well_mixed)), nullptr, tmpaddr(static_cast<lg>(nh3_well_mixed)), nullptr, tmpaddr(static_cast<lg>(n2_well_mixed)), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, tmpaddr(static_cast<lg>(tio_well_mixed)), tmpaddr(static_cast<lg>(vo_well_mixed)), tmpaddr(static_cast<lg>(h2_well_mixed)), tmpaddr(static_cast<lg>(he_well_mixed)), nullptr, tmpaddr(static_cast<lg>(na_well_mixed)), tmpaddr(static_cast<lg>(k_well_mixed)), nullptr, nullptr, tmpaddr(static_cast<lg>(li_well_mixed)), tmpaddr(static_cast<lg>(rb_well_mixed)), tmpaddr(static_cast<lg>(cs_well_mixed)), nullptr, nullptr, tmpaddr(static_cast<lg>(hcn_well_mixed)), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, Fa<double, 1>(), Fa<double, 2>(), Fa<double, 1>(), cos_zenith_angle_rts.sec<1>(RG(twod_1, twod_last, 1)), stellar_irradiance_rts.sec<1>(RG(twod_1, twod_last, 1)), tmpaddr(static_cast<lg>(l_orog)), orographic_correction_rts.sec<1>(RG(twod_1, twod_last, 1)), nullptr, nullptr, Fa<double, 2>(), Fa<double, 2>(), Fa<double, 1>(), Fa<double, 1>(), nullptr, Fa<lg, 1>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 3>(), Fa<double, 3>(), Fa<double, 3>(), tile_fraction.sec<1>(RG(tile_1, tile_last, 1)), Fa<double, 1>(), Fa<double, 1>(), tile_sw_diffuse_albedo.sec<1>(RG(rtile_1, rtile_last, 1)), tile_sw_direct_albedo.sec<1>(RG(rtile_1, rtile_last, 1)), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), radiative_cloud_fraction.sec<1>(RG(wth_1, wth_last, 1)), radiative_conv_fraction.sec<1>(RG(wth_1, wth_last, 1)), liquid_fraction.sec<1>(RG(wth_1, wth_last, 1)), frozen_fraction.sec<1>(RG(wth_1, wth_last, 1)), conv_liquid_fraction.sec<1>(RG(wth_1, wth_last, 1)), conv_frozen_fraction.sec<1>(RG(wth_1, wth_last, 1)), mcl.sec<1>(RG(wth_1, wth_last, 1)), mcf.sec<1>(RG(wth_1, wth_last, 1)), conv_liquid_mmr.sec<1>(RG(wth_1, wth_last, 1)), conv_frozen_mmr.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), sigma_ml.sec<1>(RG(wth_1, wth_last, 1)), sigma_mi.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), cloud_drop_no_conc.sec<1>(RG(wth_1, wth_last, 1)), n_ice.sec<1>(RG(wth_1, wth_last, 1)), cloud_drop_no_conc.sec<1>(RG(wth_1, wth_last, 1)), conv_frozen_number.sec<1>(RG(wth_1, wth_last, 1)), tmpaddr(static_cast<double>(constant_droplet_effective_radius)), tmpaddr(static_cast<double>(constant_droplet_effective_radius)), tmpaddr(static_cast<double>(cloud_vertical_decorr)), tmpaddr(static_cast<double>(cloud_vertical_decorr)), nullptr, tmpaddr(static_cast<double>(liu_aparam)), tmpaddr(static_cast<double>(liu_bparam)), Fa<double, 2>(), layer_heat_capacity.sec<1>(RG(wth_1, wth_last, 1)), tmpaddr(static_cast<int>(ip_source_illuminate)), nullptr, nullptr, tmpaddr(static_cast<int>(i_cloud_representation)), tmpaddr(static_cast<int>(i_overlap)), tmpaddr(static_cast<int>(i_inhom)), tmpaddr(static_cast<int>(i_cloud_entrapment)), nullptr, tmpaddr(static_cast<int>(i_cloud_liq_type_sw)), tmpaddr(static_cast<int>(i_cloud_liq_type_sw)), tmpaddr(static_cast<int>(i_cloud_ice_type_sw)), tmpaddr(static_cast<int>(i_cloud_ice_type_sw)), tmpaddr(static_cast<int>(i_drop_re)), rand_seed.sec<1>(RG(twod_1, twod_last, 1)), tmpaddr(static_cast<lg>(l_rayleigh_sw)), tmpaddr(static_cast<lg>(true)), tmpaddr(static_cast<lg>(l_aerosol_mode)), Fa<double, 3>(), Fa<double, 4>(), Fa<double, 4>(), Fa<double, 4>(), aer_mix_ratio.sec<1>(RG(mode_1, mode_last, 1)), aer_sw_absorption.sec<1>(RG(rmode_1, rmode_last, 1)), aer_sw_scattering.sec<1>(RG(rmode_1, rmode_last, 1)), aer_sw_asymmetry.sec<1>(RG(rmode_1, rmode_last, 1)), Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), tmpaddr(static_cast<lg>(sulphuric_strat_climatology)), Fa<double, 2>(), sulphuric.sec<1>(RG(wth_1, wth_last, 1)), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), tmpaddr(static_cast<lg>(true)), tmpaddr(static_cast<lg>(true)), nullptr, nullptr);
      }); }
    }
  } }
}


namespace {

int& model_call_number() {
  static int n = 0;
  return n;
}

// Fortran: n_cloud_layer etc. come in the record; the mixing ratios of the radiative gases depend on the
// model date, which a capture does not hold. The test takes it from the capture schedule: the sw kernel is
// called every n_radstep steps, calls 1, 2, 3, 36, 72 (LFRIC_KCAP_CALLS) at step (call-1)*n_radstep+1.
double model_seconds_of_call(const lfric::NamelistFile& nml) {
  if (socrates_setup::model_seconds_override() >= 0.0) return socrates_setup::model_seconds_override();  // (an integrated run)
  static int ordinal = 0;
  static const int calls[] = {1, 2, 3, 36, 72};
  const int n = calls[ordinal % 5];
  ++ordinal;
  model_call_number() = n;
  const int n_radstep = nml.get_int("radiation", "n_radstep");
  const double dt = nml.get_real("timestepping", "dt");
  return dt * ((double(n) - 1.0) * n_radstep);
}

void run(kcap::Record& r, const kcap::Context& ctx) {
  socrates_setup::init(ctx.config, r.i4s("ncell_2d_no_halos"));
  socrates_setup::gas_now(ctx.config, model_seconds_of_call(ctx.config));
  sw_code(
      r.i4s("nlayers_sw_heating_rate_rts"),
      r.i4s("ncell_2d_no_halos"),
      r.r8("sw_heating_rate_rts_data"),
      r.r8("sw_down_surf_rts_data"),
      r.r8("sw_direct_surf_rts_data"),
      r.r8("sw_down_blue_surf_rts_data"),
      r.r8("sw_direct_blue_surf_rts_data"),
      r.r8("sw_up_surf_rts_data"),
      r.r8("sw_up_toa_rts_data"),
      r.r8("sw_direct_toa_rts_data"),
      r.r8("sw_up_tile_rts_data"),
      r.r8("sw_up_blue_tile_rts_data"),
      r.r8("rho_in_wth_data"),
      r.r8("pressure_in_wth_data"),
      r.r8("temperature_in_wth_data"),
      r.r8("d_mass_data"),
      r.r8("layer_heat_capacity_data"),
      r.r8("cos_zenith_angle_rts_data"),
      r.r8("lit_fraction_rts_data"),
      r.r8("stellar_irradiance_rts_data"),
      r.r8("orographic_correction_rts_data"),
      r.r8("h2o_data"),
      r.r8("co2_data"),
      r.r8("o3_data"),
      r.r8("n2o_data"),
      r.r8("co_data"),
      r.r8("ch4_data"),
      r.r8("o2_data"),
      r.r8("so2_data"),
      r.r8("nh3_data"),
      r.r8("n2_data"),
      r.r8("h2_data"),
      r.r8("he_data"),
      r.r8("hcn_data"),
      r.r8("cs_data"),
      r.r8("k_data"),
      r.r8("li_data"),
      r.r8("na_data"),
      r.r8("rb_data"),
      r.r8("tio_data"),
      r.r8("vo_data"),
      r.r8("mr_data"),
      r.r8("mr_ice_data"),
      r.r8("n_ice_data"),
      r.r8("conv_frozen_number_data"),
      r.r8("conv_liquid_mmr_data"),
      r.r8("conv_frozen_mmr_data"),
      r.r8("radiative_cloud_fraction_data"),
      r.r8("radiative_conv_fraction_data"),
      r.r8("liquid_fraction_data"),
      r.r8("frozen_fraction_data"),
      r.r8("conv_liquid_fraction_data"),
      r.r8("conv_frozen_fraction_data"),
      r.r8("sigma_ml_data"),
      r.r8("sigma_mi_data"),
      r.r8("cloud_drop_no_conc_data"),
      r.i4("rand_seed_data"),
      r.i4("n_cloud_layer_data"),
      r.r8("tile_fraction_data"),
      r.r8("tile_sw_direct_albedo_data"),
      r.r8("tile_sw_diffuse_albedo_data"),
      r.r8("sulphuric_data"),
      r.r8("aer_mix_ratio_data"),
      r.r8("aer_sw_absorption_data"),
      r.r8("aer_sw_scattering_data"),
      r.r8("aer_sw_asymmetry_data"),
      (r.get("cloud_top_re_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("cloud_top_re_rts_data"), 1, int(r.get("cloud_top_re_rts_data").count()))),
      (r.get("cloud_top_weight_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("cloud_top_weight_rts_data"), 1, int(r.get("cloud_top_weight_rts_data").count()))),
      (r.get("warm_cloud_top_re_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("warm_cloud_top_re_rts_data"), 1, int(r.get("warm_cloud_top_re_rts_data").count()))),
      (r.get("warm_cloud_top_weight_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("warm_cloud_top_weight_rts_data"), 1, int(r.get("warm_cloud_top_weight_rts_data").count()))),
      (r.get("cloud_extinction_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("cloud_extinction_rts_data"), 1, int(r.get("cloud_extinction_rts_data").count()))),
      (r.get("cloud_weight_extinction_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("cloud_weight_extinction_rts_data"), 1, int(r.get("cloud_weight_extinction_rts_data").count()))),
      (r.get("sw_aer_optical_depth_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_aer_optical_depth_rts_data"), 1, int(r.get("sw_aer_optical_depth_rts_data").count()))),
      (r.get("sw_direct_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_direct_rts_data"), 1, int(r.get("sw_direct_rts_data").count()))),
      (r.get("sw_down_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_down_rts_data"), 1, int(r.get("sw_down_rts_data").count()))),
      (r.get("sw_up_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_up_rts_data"), 1, int(r.get("sw_up_rts_data").count()))),
      (r.get("sw_direct_clear_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_direct_clear_rts_data"), 1, int(r.get("sw_direct_clear_rts_data").count()))),
      (r.get("sw_down_clear_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_down_clear_rts_data"), 1, int(r.get("sw_down_clear_rts_data").count()))),
      (r.get("sw_up_clear_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_up_clear_rts_data"), 1, int(r.get("sw_up_clear_rts_data").count()))),
      (r.get("sw_direct_band_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_direct_band_rts_data"), 1, int(r.get("sw_direct_band_rts_data").count()))),
      (r.get("sw_down_band_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_down_band_rts_data"), 1, int(r.get("sw_down_band_rts_data").count()))),
      (r.get("sw_up_band_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_up_band_rts_data"), 1, int(r.get("sw_up_band_rts_data").count()))),
      (r.get("sw_direct_clear_band_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_direct_clear_band_rts_data"), 1, int(r.get("sw_direct_clear_band_rts_data").count()))),
      (r.get("sw_down_clear_band_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_down_clear_band_rts_data"), 1, int(r.get("sw_down_clear_band_rts_data").count()))),
      (r.get("sw_up_clear_band_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_up_clear_band_rts_data"), 1, int(r.get("sw_up_clear_band_rts_data").count()))),
      (r.get("sw_down_clear_surf_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_down_clear_surf_rts_data"), 1, int(r.get("sw_down_clear_surf_rts_data").count()))),
      (r.get("sw_up_clear_surf_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_up_clear_surf_rts_data"), 1, int(r.get("sw_up_clear_surf_rts_data").count()))),
      (r.get("sw_up_clear_toa_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_up_clear_toa_rts_data"), 1, int(r.get("sw_up_clear_toa_rts_data").count()))),
      (r.get("sw_down_clean_surf_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_down_clean_surf_rts_data"), 1, int(r.get("sw_down_clean_surf_rts_data").count()))),
      (r.get("sw_up_clean_surf_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_up_clean_surf_rts_data"), 1, int(r.get("sw_up_clean_surf_rts_data").count()))),
      (r.get("sw_up_clean_toa_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_up_clean_toa_rts_data"), 1, int(r.get("sw_up_clean_toa_rts_data").count()))),
      (r.get("sw_down_clear_clean_surf_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_down_clear_clean_surf_rts_data"), 1, int(r.get("sw_down_clear_clean_surf_rts_data").count()))),
      (r.get("sw_up_clear_clean_surf_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_up_clear_clean_surf_rts_data"), 1, int(r.get("sw_up_clear_clean_surf_rts_data").count()))),
      (r.get("sw_up_clear_clean_toa_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_up_clear_clean_toa_rts_data"), 1, int(r.get("sw_up_clear_clean_toa_rts_data").count()))),
      (r.get("sw_down_uv_surf_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_down_uv_surf_rts_data"), 1, int(r.get("sw_down_uv_surf_rts_data").count()))),
      (r.get("sw_down_uv_clear_surf_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_down_uv_clear_surf_rts_data"), 1, int(r.get("sw_down_uv_clear_surf_rts_data").count()))),
      (r.get("sw_direct_uv_surf_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_direct_uv_surf_rts_data"), 1, int(r.get("sw_direct_uv_surf_rts_data").count()))),
      (r.get("sw_direct_uv_clear_surf_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_direct_uv_clear_surf_rts_data"), 1, int(r.get("sw_direct_uv_clear_surf_rts_data").count()))),
      (r.get("sw_up_uv_surf_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_up_uv_surf_rts_data"), 1, int(r.get("sw_up_uv_surf_rts_data").count()))),
      (r.get("sw_up_uv_clear_surf_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("sw_up_uv_clear_surf_rts_data"), 1, int(r.get("sw_up_uv_clear_surf_rts_data").count()))),
      (r.get("photolysis_rates_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("photolysis_rates_rts_data"), 1, int(r.get("photolysis_rates_rts_data").count()))),
      r.i4s("ndf_wtheta"),
      r.i4s("undf_wtheta"),
      r.i4("map_wtheta"),
      r.i4s("ndf_a1_sw_dn_sf_rs"),
      r.i4s("undf_a1_sw_dn_sf_rs"),
      r.i4("map_a1_sw_dn_sf_rs"),
      r.i4s("ndf_ads2_sw_up_tile_rts"),
      r.i4s("undf_ads2_sw_up_tile_rts"),
      r.i4("map_ads2_sw_up_tile_rts"),
      r.i4s("ndf_a3_te_sw_dt_ao"),
      r.i4s("undf_a3_te_sw_dt_ao"),
      r.i4("map_a3_te_sw_dt_ao"),
      r.i4s("ndf_ads4_aer_mix_ratio"),
      r.i4s("undf_ads4_aer_mix_ratio"),
      r.i4("map_ads4_aer_mix_ratio"),
      r.i4s("ndf_a5_ar_sw_an"),
      r.i4s("undf_a5_ar_sw_an"),
      r.i4("map_a5_ar_sw_an"),
      r.i4s("ndf_ads6_sw_direct_rts"),
      r.i4s("undf_ads6_sw_direct_rts"),
      r.i4("map_ads6_sw_direct_rts"),
      r.i4s("ndf_a7_sw_dt_bd_rs"),
      r.i4s("undf_a7_sw_dt_bd_rs"),
      r.i4("map_a7_sw_dt_bd_rs"),
      r.i4s("ndf_a8_ps_rs_rs"),
      r.i4s("undf_a8_ps_rs_rs"),
      r.i4("map_a8_ps_rs_rs"));
}

}  // namespace

LFRIC_KCAP_KERNEL("sw", run);

}  // namespace lfric::physics
