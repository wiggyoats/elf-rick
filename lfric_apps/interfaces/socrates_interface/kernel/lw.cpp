// lw_kernel_mod (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "interfaces/socrates_interface/kernel/lw.hpp"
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
#include "interfaces/socrates_interface/kernel/lw_device_gen.hpp"
#include "socrates/socrates_def_diag.hpp"

namespace lfric::physics {

// lw_code (lw_kernel_mod.f90 lines 268-754)
void lw_code(int nlayers, int n_profile, double* lw_heating_rate_rts_p, double* lw_down_surf_rts_p, double* lw_up_surf_rts_p, double* lw_up_toa_rts_p, double* lw_up_tile_rts_p, double* rho_in_wth_p, double* pressure_in_wth_p, double* temperature_in_wth_p, double* t_layer_boundaries_p, double* d_mass_p, double* layer_heat_capacity_p, double* h2o_p, double* co2_p, double* o3_p, double* n2o_p, double* co_p, double* ch4_p, double* o2_p, double* so2_p, double* nh3_p, double* n2_p, double* h2_p, double* he_p, double* hcn_p, double* cs_p, double* potassium_p, double* li_p, double* na_p, double* rb_p, double* tio_p, double* vo_p, double* mcl_p, double* mcf_p, double* n_ice_p, double* conv_frozen_number_p, double* conv_liquid_mmr_p, double* conv_frozen_mmr_p, double* radiative_cloud_fraction_p, double* radiative_conv_fraction_p, double* liquid_fraction_p, double* frozen_fraction_p, double* conv_liquid_fraction_p, double* conv_frozen_fraction_p, double* sigma_ml_p, double* sigma_mi_p, double* cloud_drop_no_conc_p, int* rand_seed_p, int* n_cloud_layer_p, double* tile_fraction_p, double* tile_temperature_p, double* tile_lw_albedo_p, double* sulphuric_p, double* aer_mix_ratio_p, double* aer_lw_absorption_p, double* aer_lw_scattering_p, double* aer_lw_asymmetry_p, Fa<double, 1> cloud_cover_rts_a, Fa<double, 1> cloud_fraction_rts_a, Fa<double, 1> cloud_droplet_re_rts_a, Fa<double, 1> liq_cloud_frac_rts_a, Fa<double, 1> liq_conv_frac_rts_a, Fa<double, 1> ice_cloud_frac_rts_a, Fa<double, 1> ice_conv_frac_rts_a, Fa<double, 1> liq_cloud_mmr_rts_a, Fa<double, 1> liq_conv_mmr_rts_a, Fa<double, 1> ice_cloud_mmr_rts_a, Fa<double, 1> ice_conv_mmr_rts_a, Fa<double, 1> liq_cloud_path_rts_a, Fa<double, 1> ice_cloud_path_rts_a, Fa<double, 1> cloud_absorptivity_rts_a, Fa<double, 1> cloud_weight_absorptivity_rts_a, Fa<double, 1> lw_aer_optical_depth_rts_a, Fa<double, 1> lw_down_rts_a, Fa<double, 1> lw_up_rts_a, Fa<double, 1> lw_down_clear_rts_a, Fa<double, 1> lw_up_clear_rts_a, Fa<double, 1> lw_down_band_rts_a, Fa<double, 1> lw_up_band_rts_a, Fa<double, 1> lw_down_clear_band_rts_a, Fa<double, 1> lw_up_clear_band_rts_a, Fa<double, 1> lw_down_clear_surf_rts_a, Fa<double, 1> lw_up_clear_surf_rts_a, Fa<double, 1> lw_up_clear_toa_rts_a, Fa<double, 1> lw_down_clean_surf_rts_a, Fa<double, 1> lw_up_clean_surf_rts_a, Fa<double, 1> lw_up_clean_toa_rts_a, Fa<double, 1> lw_down_clear_clean_surf_rts_a, Fa<double, 1> lw_up_clear_clean_surf_rts_a, Fa<double, 1> lw_up_clear_clean_toa_rts_a, int ndf_wth, int undf_wth, int* map_wth_p, int ndf_2d, int undf_2d, int* map_2d_p, int ndf_tile, int undf_tile, int* map_tile_p, int ndf_flux, int undf_flux, int* map_flux_p, int ndf_rtile, int undf_rtile, int* map_rtile_p, int ndf_mode, int undf_mode, int* map_mode_p, int ndf_rmode, int undf_rmode, int* map_rmode_p, int ndf_bflux, int undf_bflux, int* map_bflux_p) {
  using radiation_config_mod_all::i_cloud_ice_type_lw;
  using radiation_config_mod_all::i_cloud_liq_type_lw;
  using radiation_config_mod_all::cloud_vertical_decorr;
  using radiation_config_mod_all::constant_droplet_effective_radius;
  using radiation_config_mod_all::liu_aparam;
  using radiation_config_mod_all::liu_bparam;
  using aerosol_config_mod_soc::l_radaer;
  using aerosol_config_mod_soc::sulphuric_strat_climatology;
  using aerosol_config_mod_soc::easyaerosol_lw;
  using jules_control_init_mod::n_surf_tile;
  using socrates_init_mod::n_lw_band;
  using socrates_init_mod::lw_11um;
  using socrates_init_mod::i_scatter_method_lw;
  using socrates_init_mod::i_cloud_representation;
  using socrates_init_mod::i_overlap;
  using socrates_init_mod::i_inhom;
  using socrates_init_mod::i_cloud_entrapment;
  using socrates_init_mod::i_drop_re;
  using um_physics_init_mod::n_aer_mode_lw;
  using um_physics_init_mod::mode_dimen;
  using um_physics_init_mod::lw_band_mode;
  const auto& ip_source_thermal = rad_pcf::ip_infra_red;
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
  using tuning_segments_mod_soc::lw_seg_limit_size;
  Fa<double, 1> lw_heating_rate_rts(lw_heating_rate_rts_p, 1, undf_wth);
  Fa<double, 1> lw_down_surf_rts(lw_down_surf_rts_p, 1, undf_2d);
  Fa<double, 1> lw_up_surf_rts(lw_up_surf_rts_p, 1, undf_2d);
  Fa<double, 1> lw_up_toa_rts(lw_up_toa_rts_p, 1, undf_2d);
  Fa<double, 1> lw_up_tile_rts(lw_up_tile_rts_p, 1, undf_tile);
  Fa<double, 1> rho_in_wth(rho_in_wth_p, 1, undf_wth);
  Fa<double, 1> pressure_in_wth(pressure_in_wth_p, 1, undf_wth);
  Fa<double, 1> temperature_in_wth(temperature_in_wth_p, 1, undf_wth);
  Fa<double, 1> t_layer_boundaries(t_layer_boundaries_p, 1, undf_flux);
  Fa<double, 1> d_mass(d_mass_p, 1, undf_wth);
  Fa<double, 1> layer_heat_capacity(layer_heat_capacity_p, 1, undf_wth);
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
  Fa<double, 1> tile_temperature(tile_temperature_p, 1, undf_tile);
  Fa<double, 1> tile_lw_albedo(tile_lw_albedo_p, 1, undf_rtile);
  Fa<double, 1> sulphuric(sulphuric_p, 1, undf_wth);
  Fa<double, 1> aer_mix_ratio(aer_mix_ratio_p, 1, undf_mode);
  Fa<double, 1> aer_lw_absorption(aer_lw_absorption_p, 1, undf_rmode);
  Fa<double, 1> aer_lw_scattering(aer_lw_scattering_p, 1, undf_rmode);
  Fa<double, 1> aer_lw_asymmetry(aer_lw_asymmetry_p, 1, undf_rmode);
  Fa<double, 1> cloud_cover_rts = cloud_cover_rts_a;
  Fa<double, 1> cloud_fraction_rts = cloud_fraction_rts_a;
  Fa<double, 1> cloud_droplet_re_rts = cloud_droplet_re_rts_a;
  Fa<double, 1> liq_cloud_frac_rts = liq_cloud_frac_rts_a;
  Fa<double, 1> liq_conv_frac_rts = liq_conv_frac_rts_a;
  Fa<double, 1> ice_cloud_frac_rts = ice_cloud_frac_rts_a;
  Fa<double, 1> ice_conv_frac_rts = ice_conv_frac_rts_a;
  Fa<double, 1> liq_cloud_mmr_rts = liq_cloud_mmr_rts_a;
  Fa<double, 1> liq_conv_mmr_rts = liq_conv_mmr_rts_a;
  Fa<double, 1> ice_cloud_mmr_rts = ice_cloud_mmr_rts_a;
  Fa<double, 1> ice_conv_mmr_rts = ice_conv_mmr_rts_a;
  Fa<double, 1> liq_cloud_path_rts = liq_cloud_path_rts_a;
  Fa<double, 1> ice_cloud_path_rts = ice_cloud_path_rts_a;
  Fa<double, 1> cloud_absorptivity_rts = cloud_absorptivity_rts_a;
  Fa<double, 1> cloud_weight_absorptivity_rts = cloud_weight_absorptivity_rts_a;
  Fa<double, 1> lw_aer_optical_depth_rts = lw_aer_optical_depth_rts_a;
  Fa<double, 1> lw_down_rts = lw_down_rts_a;
  Fa<double, 1> lw_up_rts = lw_up_rts_a;
  Fa<double, 1> lw_down_clear_rts = lw_down_clear_rts_a;
  Fa<double, 1> lw_up_clear_rts = lw_up_clear_rts_a;
  Fa<double, 1> lw_down_band_rts = lw_down_band_rts_a;
  Fa<double, 1> lw_up_band_rts = lw_up_band_rts_a;
  Fa<double, 1> lw_down_clear_band_rts = lw_down_clear_band_rts_a;
  Fa<double, 1> lw_up_clear_band_rts = lw_up_clear_band_rts_a;
  Fa<double, 1> lw_down_clear_surf_rts = lw_down_clear_surf_rts_a;
  Fa<double, 1> lw_up_clear_surf_rts = lw_up_clear_surf_rts_a;
  Fa<double, 1> lw_up_clear_toa_rts = lw_up_clear_toa_rts_a;
  Fa<double, 1> lw_down_clean_surf_rts = lw_down_clean_surf_rts_a;
  Fa<double, 1> lw_up_clean_surf_rts = lw_up_clean_surf_rts_a;
  Fa<double, 1> lw_up_clean_toa_rts = lw_up_clean_toa_rts_a;
  Fa<double, 1> lw_down_clear_clean_surf_rts = lw_down_clear_clean_surf_rts_a;
  Fa<double, 1> lw_up_clear_clean_surf_rts = lw_up_clear_clean_surf_rts_a;
  Fa<double, 1> lw_up_clear_clean_toa_rts = lw_up_clear_clean_toa_rts_a;
  Fa<int, 2> map_wth(map_wth_p, 1, ndf_wth, 1, n_profile);
  Fa<int, 2> map_2d(map_2d_p, 1, ndf_2d, 1, n_profile);
  Fa<int, 2> map_tile(map_tile_p, 1, ndf_tile, 1, n_profile);
  Fa<int, 2> map_flux(map_flux_p, 1, ndf_flux, 1, n_profile);
  Fa<int, 2> map_rtile(map_rtile_p, 1, ndf_rtile, 1, n_profile);
  Fa<int, 2> map_mode(map_mode_p, 1, ndf_mode, 1, n_profile);
  Fa<int, 2> map_rmode(map_rmode_p, 1, ndf_rmode, 1, n_profile);
  Fa<int, 2> map_bflux(map_bflux_p, 1, ndf_bflux, 1, n_profile);
  [[maybe_unused]] int n_profile_list = uninit_value<int>();
  [[maybe_unused]] int n_profile_list_seg = uninit_value<int>();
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
  [[maybe_unused]] int twod_1 = uninit_value<int>();
  [[maybe_unused]] int twod_last = uninit_value<int>();
  strdiag lw_diag;
  [[maybe_unused]] lg l_aerosol_mode = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] int max_threads = uninit_value<int>();
  [[maybe_unused]] int soc_lw_block = uninit_value<int>();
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
  rtile_last = ((map_rtile(1, 1) + ((n_profile * n_lw_band) * n_surf_tile)) - 1);
  mode_1 = (map_mode(1, 1) + 1);
  mode_last = ((map_mode(1, 1) + ((n_profile * ((nlayers + 1))) * mode_dimen)) - 1);
  rmode_1 = (map_rmode(1, 1) + 1);
  rmode_last = ((map_rmode(1, 1) + ((n_profile * ((nlayers + 1))) * lw_band_mode)) - 1);
  flux_0 = map_flux(1, 1);
  flux_last = ((map_flux(1, 1) + (n_profile * ((nlayers + 1)))) - 1);
  bflux_0 = map_bflux(1, 1);
  bflux_last = ((map_bflux(1, 1) + ((n_profile * n_lw_band) * ((nlayers + 1)))) - 1);
  twod_1 = map_2d(1, 1);
  twod_last = ((map_2d(1, 1) + n_profile) - 1);
  lw_diag.heating_rate.point(Fa<double, 2>(lw_heating_rate_rts.sec<1>(RG(wth_0, wth_last, 1)).p, 0, nlayers, 1, n_profile));
  lw_diag.flux_up_tile.point(Fa<double, 2>(lw_up_tile_rts.sec<1>(RG(tile_1, tile_last, 1)).p, 1, n_surf_tile, 1, n_profile));
  lw_diag.flux_down_surf.point(Fa<double, 1>(lw_down_surf_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
  lw_diag.flux_up_surf.point(Fa<double, 1>(lw_up_surf_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
  lw_diag.flux_up_toa.point(Fa<double, 1>(lw_up_toa_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
  if ((!(lw_down_rts.p == nullptr))) lw_diag.flux_down.point(Fa<double, 2>(lw_down_rts.sec<1>(RG(flux_0, flux_last, 1)).p, 0, nlayers, 1, n_profile));
  if ((!(lw_up_rts.p == nullptr))) lw_diag.flux_up.point(Fa<double, 2>(lw_up_rts.sec<1>(RG(flux_0, flux_last, 1)).p, 0, nlayers, 1, n_profile));
  if ((!(lw_down_clear_rts.p == nullptr))) lw_diag.flux_down_clear.point(Fa<double, 2>(lw_down_clear_rts.sec<1>(RG(flux_0, flux_last, 1)).p, 0, nlayers, 1, n_profile));
  if ((!(lw_up_clear_rts.p == nullptr))) lw_diag.flux_up_clear.point(Fa<double, 2>(lw_up_clear_rts.sec<1>(RG(flux_0, flux_last, 1)).p, 0, nlayers, 1, n_profile));
  if ((!(lw_down_band_rts.p == nullptr))) lw_diag.flux_down_band.point(Fa<double, 3>(lw_down_band_rts.sec<1>(RG(bflux_0, bflux_last, 1)).p, 0, nlayers, 1, n_lw_band, 1, n_profile));
  if ((!(lw_up_band_rts.p == nullptr))) lw_diag.flux_up_band.point(Fa<double, 3>(lw_up_band_rts.sec<1>(RG(bflux_0, bflux_last, 1)).p, 0, nlayers, 1, n_lw_band, 1, n_profile));
  if ((!(lw_down_clear_band_rts.p == nullptr))) lw_diag.flux_down_clear_band.point(Fa<double, 3>(lw_down_clear_band_rts.sec<1>(RG(bflux_0, bflux_last, 1)).p, 0, nlayers, 1, n_lw_band, 1, n_profile));
  if ((!(lw_up_clear_band_rts.p == nullptr))) lw_diag.flux_up_clear_band.point(Fa<double, 3>(lw_up_clear_band_rts.sec<1>(RG(bflux_0, bflux_last, 1)).p, 0, nlayers, 1, n_lw_band, 1, n_profile));
  if ((!(lw_down_clear_surf_rts.p == nullptr))) lw_diag.flux_down_clear_surf.point(Fa<double, 1>(lw_down_clear_surf_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
  if ((!(lw_up_clear_surf_rts.p == nullptr))) lw_diag.flux_up_clear_surf.point(Fa<double, 1>(lw_up_clear_surf_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
  if ((!(lw_up_clear_toa_rts.p == nullptr))) lw_diag.flux_up_clear_toa.point(Fa<double, 1>(lw_up_clear_toa_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
  if ((!(lw_down_clean_surf_rts.p == nullptr))) lw_diag.flux_down_clean_surf.point(Fa<double, 1>(lw_down_clean_surf_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
  if ((!(lw_up_clean_surf_rts.p == nullptr))) lw_diag.flux_up_clean_surf.point(Fa<double, 1>(lw_up_clean_surf_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
  if ((!(lw_up_clean_toa_rts.p == nullptr))) lw_diag.flux_up_clean_toa.point(Fa<double, 1>(lw_up_clean_toa_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
  if ((!(lw_down_clear_clean_surf_rts.p == nullptr))) lw_diag.flux_down_clear_clean_surf.point(Fa<double, 1>(lw_down_clear_clean_surf_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
  if ((!(lw_up_clear_clean_surf_rts.p == nullptr))) lw_diag.flux_up_clear_clean_surf.point(Fa<double, 1>(lw_up_clear_clean_surf_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
  if ((!(lw_up_clear_clean_toa_rts.p == nullptr))) lw_diag.flux_up_clear_clean_toa.point(Fa<double, 1>(lw_up_clear_clean_toa_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
  if ((!(cloud_cover_rts.p == nullptr))) lw_diag.total_cloud_cover.point(Fa<double, 1>(cloud_cover_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
  if ((!(cloud_fraction_rts.p == nullptr))) lw_diag.total_cloud_fraction.point(Fa<double, 2>(cloud_fraction_rts.sec<1>(RG(wth_0, wth_last, 1)).p, 0, nlayers, 1, n_profile));
  if ((!(cloud_droplet_re_rts.p == nullptr))) lw_diag.liq_dim.point(Fa<double, 2>(cloud_droplet_re_rts.sec<1>(RG(wth_0, wth_last, 1)).p, 0, nlayers, 1, n_profile));
  if ((!(liq_cloud_frac_rts.p == nullptr))) lw_diag.liq_frac.point(Fa<double, 2>(liq_cloud_frac_rts.sec<1>(RG(wth_0, wth_last, 1)).p, 0, nlayers, 1, n_profile));
  if ((!(liq_conv_frac_rts.p == nullptr))) lw_diag.liq_conv_frac.point(Fa<double, 2>(liq_conv_frac_rts.sec<1>(RG(wth_0, wth_last, 1)).p, 0, nlayers, 1, n_profile));
  if ((!(ice_cloud_frac_rts.p == nullptr))) lw_diag.ice_frac.point(Fa<double, 2>(ice_cloud_frac_rts.sec<1>(RG(wth_0, wth_last, 1)).p, 0, nlayers, 1, n_profile));
  if ((!(ice_conv_frac_rts.p == nullptr))) lw_diag.ice_conv_frac.point(Fa<double, 2>(ice_conv_frac_rts.sec<1>(RG(wth_0, wth_last, 1)).p, 0, nlayers, 1, n_profile));
  if ((!(liq_cloud_mmr_rts.p == nullptr))) lw_diag.liq_mmr.point(Fa<double, 2>(liq_cloud_mmr_rts.sec<1>(RG(wth_0, wth_last, 1)).p, 0, nlayers, 1, n_profile));
  if ((!(liq_conv_mmr_rts.p == nullptr))) lw_diag.liq_conv_mmr.point(Fa<double, 2>(liq_conv_mmr_rts.sec<1>(RG(wth_0, wth_last, 1)).p, 0, nlayers, 1, n_profile));
  if ((!(ice_cloud_mmr_rts.p == nullptr))) lw_diag.ice_mmr.point(Fa<double, 2>(ice_cloud_mmr_rts.sec<1>(RG(wth_0, wth_last, 1)).p, 0, nlayers, 1, n_profile));
  if ((!(ice_conv_mmr_rts.p == nullptr))) lw_diag.ice_conv_mmr.point(Fa<double, 2>(ice_conv_mmr_rts.sec<1>(RG(wth_0, wth_last, 1)).p, 0, nlayers, 1, n_profile));
  if ((!(liq_cloud_path_rts.p == nullptr))) lw_diag.liq_path.point(Fa<double, 1>(liq_cloud_path_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
  if ((!(ice_cloud_path_rts.p == nullptr))) lw_diag.ice_path.point(Fa<double, 1>(ice_cloud_path_rts.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
  if ((!(cloud_absorptivity_rts.p == nullptr))) lw_diag.cloud_absorptivity.point(Fa<double, 2>(cloud_absorptivity_rts.sec<1>(RG(wth_0, wth_last, 1)).p, 0, nlayers, 1, n_profile));
  if ((!(cloud_weight_absorptivity_rts.p == nullptr))) lw_diag.cloud_weight_absorptivity.point(Fa<double, 2>(cloud_weight_absorptivity_rts.sec<1>(RG(wth_0, wth_last, 1)).p, 0, nlayers, 1, n_profile));
  if ((!(lw_aer_optical_depth_rts.p == nullptr))) lw_diag.aerosol_optical_depth.point(Fa<double, 3>(lw_aer_optical_depth_rts.sec<1>(RG(wth_0, wth_last, 1)).p, 0, nlayers, lw_11um, lw_11um, 1, n_profile));
  if ((l_radaer || easyaerosol_lw)) {
    l_aerosol_mode = true;  // lines 587-587
  } else {
    l_aerosol_mode = false;
  }
  // the opt-in device path (LFRIC_RAD_DEVICE, socrates/rad_device.hpp): the same columns through the same steps, together
  if (rad_dev::enabled(i_cloud_representation, i_inhom)) {
    std::vector<rad_dev::Segment> segments =
        rad_dev::make_segments(n_cloud_layer.sec<1>(RG(twod_1, twod_last, 1)), nlayers, [](int) { return true; });
    rad_dev::run(segments, [&](rad_dev::Segment& segment, rad_dev::RunesDev& state) {
      int& k = segment.n_cloud_layer;
      const Fal<int, 1>& profile_list = segment.profile_list;
      const int seg_start = 1, seg_end = profile_list.ext[0], n_profile_list_seg = seg_end;
      state.begin(LFRIC_LW_RUNES_ARGS);
    });
    return;
  }
  // (!$ max_threads = omp_get_max_threads(): the host threads)
  max_threads = Kokkos::DefaultHostExecutionSpace().concurrency();
  { const int _e1 = nlayers;
  for (k = 0; k <= _e1; ++k) {
    {
      const auto _v9 = fview(n_cloud_layer.sec<1>(RG(twod_1, twod_last, 1)));
      std::vector<int> _pk;
      for (int _i2 = 1; _i2 <= _v9.ext[0]; ++_i2) if ((_v9.at(_i2) == k)) _pk.push_back(_i2);
      profile_list.allocate(1, int(_pk.size()));
      for (std::size_t _q = 0; _q < _pk.size(); ++_q) profile_list(int(_q) + 1) = _pk[_q];
    }
    n_profile_list = fsize(profile_list);
    if ((n_profile_list > 0)) {
      ncols_per_thread = static_cast<int>(std::ceil((static_cast<double>(n_profile_list) / static_cast<double>(max_threads))));
      nblocks = (static_cast<int>(std::ceil((static_cast<double>(ncols_per_thread) / static_cast<double>(lw_seg_limit_size)))) * max_threads);
      soc_lw_block = static_cast<int>(std::ceil((static_cast<double>(n_profile_list) / static_cast<double>(nblocks))));
      { const int _e10 = n_profile_list; const int _s11 = soc_lw_block;
      // the segments in parallel ($OMP do SCHEDULE(STATIC); seg_start, seg_end and n_profile_list_seg private)
      std::vector<int> seg_starts;
      for (ll = 1; _s11 > 0 ? ll <= _e10 : ll >= _e10; ll += _s11) seg_starts.push_back(ll);
      Kokkos::parallel_for("lw_segments", Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(0, int(seg_starts.size())),
                           [&](const int iseg) {
        int seg_start, seg_end, n_profile_list_seg;
        seg_start = seg_starts[iseg];
        if (((((seg_start + soc_lw_block)) - 1) >= n_profile_list)) {
          seg_end = n_profile_list;
          n_profile_list_seg = (((seg_end - seg_start)) + 1);
        } else {
          seg_end = (((seg_start + soc_lw_block)) - 1);
          n_profile_list_seg = soc_lw_block;
        }
        runes(n_profile_list_seg, nlayers, lw_diag, nullptr, tmpaddr(std::string("lw")), nullptr, profile_list.sec<1>(RG(seg_start, seg_end, 1)), tmpaddr(static_cast<int>((nlayers + 1))), nullptr, &k, tmpaddr(static_cast<int>(n_aer_mode_lw)), nullptr, tmpaddr(static_cast<int>(n_surf_tile)), nullptr, Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), pressure_in_wth.sec<1>(RG(wth_1, wth_last, 1)), temperature_in_wth.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), t_layer_boundaries.sec<1>(RG(flux_0, flux_last, 1)), Fa<double, 1>(), Fa<double, 1>(), d_mass.sec<1>(RG(wth_1, wth_last, 1)), rho_in_wth.sec<1>(RG(wth_1, wth_last, 1)), h2o.sec<1>(RG(wth_1, wth_last, 1)), co2.sec<1>(RG(wth_1, wth_last, 1)), o3.sec<1>(RG(wth_1, wth_last, 1)), n2o.sec<1>(RG(wth_1, wth_last, 1)), co.sec<1>(RG(wth_1, wth_last, 1)), ch4.sec<1>(RG(wth_1, wth_last, 1)), o2.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), so2.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), nh3.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), n2.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), tio.sec<1>(RG(wth_1, wth_last, 1)), vo.sec<1>(RG(wth_1, wth_last, 1)), h2.sec<1>(RG(wth_1, wth_last, 1)), he.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), na.sec<1>(RG(wth_1, wth_last, 1)), potassium.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), li.sec<1>(RG(wth_1, wth_last, 1)), rb.sec<1>(RG(wth_1, wth_last, 1)), cs.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), hcn.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), tmpaddr(static_cast<double>(h2o_mix_ratio_now)), tmpaddr(static_cast<double>(co2_mix_ratio_now)), tmpaddr(static_cast<double>(o3_mix_ratio_now)), tmpaddr(static_cast<double>(n2o_mix_ratio_now)), tmpaddr(static_cast<double>(co_mix_ratio_now)), tmpaddr(static_cast<double>(ch4_mix_ratio_now)), tmpaddr(static_cast<double>(o2_mix_ratio_now)), nullptr, tmpaddr(static_cast<double>(so2_mix_ratio_now)), nullptr, tmpaddr(static_cast<double>(nh3_mix_ratio_now)), nullptr, tmpaddr(static_cast<double>(n2_mix_ratio_now)), tmpaddr(static_cast<double>(cfc11_mix_ratio_now)), tmpaddr(static_cast<double>(cfc12_mix_ratio_now)), tmpaddr(static_cast<double>(cfc113_mix_ratio_now)), tmpaddr(static_cast<double>(hcfc22_mix_ratio_now)), nullptr, tmpaddr(static_cast<double>(hfc134a_mix_ratio_now)), nullptr, tmpaddr(static_cast<double>(tio_mix_ratio_now)), tmpaddr(static_cast<double>(vo_mix_ratio_now)), tmpaddr(static_cast<double>(h2_mix_ratio_now)), tmpaddr(static_cast<double>(he_mix_ratio_now)), nullptr, tmpaddr(static_cast<double>(na_mix_ratio_now)), tmpaddr(static_cast<double>(k_mix_ratio_now)), nullptr, nullptr, tmpaddr(static_cast<double>(li_mix_ratio_now)), tmpaddr(static_cast<double>(rb_mix_ratio_now)), tmpaddr(static_cast<double>(cs_mix_ratio_now)), nullptr, nullptr, tmpaddr(static_cast<double>(hcn_mix_ratio_now)), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, tmpaddr(static_cast<lg>(h2o_well_mixed)), tmpaddr(static_cast<lg>(co2_well_mixed)), tmpaddr(static_cast<lg>(o3_well_mixed)), tmpaddr(static_cast<lg>(n2o_well_mixed)), tmpaddr(static_cast<lg>(co_well_mixed)), tmpaddr(static_cast<lg>(ch4_well_mixed)), tmpaddr(static_cast<lg>(o2_well_mixed)), nullptr, tmpaddr(static_cast<lg>(so2_well_mixed)), nullptr, tmpaddr(static_cast<lg>(nh3_well_mixed)), nullptr, tmpaddr(static_cast<lg>(n2_well_mixed)), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, tmpaddr(static_cast<lg>(tio_well_mixed)), tmpaddr(static_cast<lg>(vo_well_mixed)), tmpaddr(static_cast<lg>(h2_well_mixed)), tmpaddr(static_cast<lg>(he_well_mixed)), nullptr, tmpaddr(static_cast<lg>(na_well_mixed)), tmpaddr(static_cast<lg>(k_well_mixed)), nullptr, nullptr, tmpaddr(static_cast<lg>(li_well_mixed)), tmpaddr(static_cast<lg>(rb_well_mixed)), tmpaddr(static_cast<lg>(cs_well_mixed)), nullptr, nullptr, tmpaddr(static_cast<lg>(hcn_well_mixed)), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, Fa<double, 1>(), Fa<double, 2>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), nullptr, Fa<double, 1>(), nullptr, nullptr, Fa<double, 2>(), Fa<double, 2>(), Fa<double, 1>(), Fa<double, 1>(), nullptr, Fa<lg, 1>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 3>(), Fa<double, 3>(), Fa<double, 3>(), tile_fraction.sec<1>(RG(tile_1, tile_last, 1)), tile_temperature.sec<1>(RG(tile_1, tile_last, 1)), Fa<double, 1>(), tile_lw_albedo.sec<1>(RG(rtile_1, rtile_last, 1)), Fa<double, 1>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), radiative_cloud_fraction.sec<1>(RG(wth_1, wth_last, 1)), radiative_conv_fraction.sec<1>(RG(wth_1, wth_last, 1)), liquid_fraction.sec<1>(RG(wth_1, wth_last, 1)), frozen_fraction.sec<1>(RG(wth_1, wth_last, 1)), conv_liquid_fraction.sec<1>(RG(wth_1, wth_last, 1)), conv_frozen_fraction.sec<1>(RG(wth_1, wth_last, 1)), mcl.sec<1>(RG(wth_1, wth_last, 1)), mcf.sec<1>(RG(wth_1, wth_last, 1)), conv_liquid_mmr.sec<1>(RG(wth_1, wth_last, 1)), conv_frozen_mmr.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), sigma_ml.sec<1>(RG(wth_1, wth_last, 1)), sigma_mi.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), cloud_drop_no_conc.sec<1>(RG(wth_1, wth_last, 1)), n_ice.sec<1>(RG(wth_1, wth_last, 1)), cloud_drop_no_conc.sec<1>(RG(wth_1, wth_last, 1)), conv_frozen_number.sec<1>(RG(wth_1, wth_last, 1)), tmpaddr(static_cast<double>(constant_droplet_effective_radius)), tmpaddr(static_cast<double>(constant_droplet_effective_radius)), tmpaddr(static_cast<double>(cloud_vertical_decorr)), tmpaddr(static_cast<double>(cloud_vertical_decorr)), nullptr, tmpaddr(static_cast<double>(liu_aparam)), tmpaddr(static_cast<double>(liu_bparam)), Fa<double, 2>(), layer_heat_capacity.sec<1>(RG(wth_1, wth_last, 1)), tmpaddr(static_cast<int>(ip_source_thermal)), tmpaddr(static_cast<int>(i_scatter_method_lw)), nullptr, tmpaddr(static_cast<int>(i_cloud_representation)), tmpaddr(static_cast<int>(i_overlap)), tmpaddr(static_cast<int>(i_inhom)), tmpaddr(static_cast<int>(i_cloud_entrapment)), nullptr, tmpaddr(static_cast<int>(i_cloud_liq_type_lw)), tmpaddr(static_cast<int>(i_cloud_liq_type_lw)), tmpaddr(static_cast<int>(i_cloud_ice_type_lw)), tmpaddr(static_cast<int>(i_cloud_ice_type_lw)), tmpaddr(static_cast<int>(i_drop_re)), rand_seed.sec<1>(RG(twod_1, twod_last, 1)), nullptr, tmpaddr(static_cast<lg>(true)), tmpaddr(static_cast<lg>(l_aerosol_mode)), Fa<double, 3>(), Fa<double, 4>(), Fa<double, 4>(), Fa<double, 4>(), aer_mix_ratio.sec<1>(RG(mode_1, mode_last, 1)), aer_lw_absorption.sec<1>(RG(rmode_1, rmode_last, 1)), aer_lw_scattering.sec<1>(RG(rmode_1, rmode_last, 1)), aer_lw_asymmetry.sec<1>(RG(rmode_1, rmode_last, 1)), Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), tmpaddr(static_cast<lg>(sulphuric_strat_climatology)), Fa<double, 2>(), sulphuric.sec<1>(RG(wth_1, wth_last, 1)), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), tmpaddr(static_cast<lg>(true)), tmpaddr(static_cast<lg>(true)), nullptr, nullptr);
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
// model date, which a capture does not hold. The test takes it from the capture schedule: the lw kernel is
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
  lw_code(
      r.i4s("nlayers_lw_heating_rate_rts"),
      r.i4s("ncell_2d_no_halos"),
      r.r8("lw_heating_rate_rts_data"),
      r.r8("lw_down_surf_rts_data"),
      r.r8("lw_up_surf_rts_data"),
      r.r8("lw_up_toa_rts_data"),
      r.r8("lw_up_tile_rts_data"),
      r.r8("rho_in_wth_data"),
      r.r8("pressure_in_wth_data"),
      r.r8("temperature_in_wth_data"),
      r.r8("t_layer_boundaries_data"),
      r.r8("d_mass_data"),
      r.r8("layer_heat_capacity_data"),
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
      r.r8("tile_temperature_data"),
      r.r8("tile_lw_albedo_data"),
      r.r8("sulphuric_data"),
      r.r8("aer_mix_ratio_data"),
      r.r8("aer_lw_absorption_data"),
      r.r8("aer_lw_scattering_data"),
      r.r8("aer_lw_asymmetry_data"),
      (r.get("cloud_cover_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("cloud_cover_rts_data"), 1, int(r.get("cloud_cover_rts_data").count()))),
      (r.get("cloud_fraction_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("cloud_fraction_rts_data"), 1, int(r.get("cloud_fraction_rts_data").count()))),
      (r.get("cloud_droplet_re_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("cloud_droplet_re_rts_data"), 1, int(r.get("cloud_droplet_re_rts_data").count()))),
      (r.get("liq_cloud_frac_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("liq_cloud_frac_rts_data"), 1, int(r.get("liq_cloud_frac_rts_data").count()))),
      (r.get("liq_conv_frac_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("liq_conv_frac_rts_data"), 1, int(r.get("liq_conv_frac_rts_data").count()))),
      (r.get("ice_cloud_frac_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("ice_cloud_frac_rts_data"), 1, int(r.get("ice_cloud_frac_rts_data").count()))),
      (r.get("ice_conv_frac_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("ice_conv_frac_rts_data"), 1, int(r.get("ice_conv_frac_rts_data").count()))),
      (r.get("liq_cloud_mmr_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("liq_cloud_mmr_rts_data"), 1, int(r.get("liq_cloud_mmr_rts_data").count()))),
      (r.get("liq_conv_mmr_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("liq_conv_mmr_rts_data"), 1, int(r.get("liq_conv_mmr_rts_data").count()))),
      (r.get("ice_cloud_mmr_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("ice_cloud_mmr_rts_data"), 1, int(r.get("ice_cloud_mmr_rts_data").count()))),
      (r.get("ice_conv_mmr_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("ice_conv_mmr_rts_data"), 1, int(r.get("ice_conv_mmr_rts_data").count()))),
      (r.get("liq_cloud_path_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("liq_cloud_path_rts_data"), 1, int(r.get("liq_cloud_path_rts_data").count()))),
      (r.get("ice_cloud_path_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("ice_cloud_path_rts_data"), 1, int(r.get("ice_cloud_path_rts_data").count()))),
      (r.get("cloud_absorptivity_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("cloud_absorptivity_rts_data"), 1, int(r.get("cloud_absorptivity_rts_data").count()))),
      (r.get("cloud_weight_absorptivity_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("cloud_weight_absorptivity_rts_data"), 1, int(r.get("cloud_weight_absorptivity_rts_data").count()))),
      (r.get("lw_aer_optical_depth_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("lw_aer_optical_depth_rts_data"), 1, int(r.get("lw_aer_optical_depth_rts_data").count()))),
      (r.get("lw_down_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("lw_down_rts_data"), 1, int(r.get("lw_down_rts_data").count()))),
      (r.get("lw_up_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("lw_up_rts_data"), 1, int(r.get("lw_up_rts_data").count()))),
      (r.get("lw_down_clear_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("lw_down_clear_rts_data"), 1, int(r.get("lw_down_clear_rts_data").count()))),
      (r.get("lw_up_clear_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("lw_up_clear_rts_data"), 1, int(r.get("lw_up_clear_rts_data").count()))),
      (r.get("lw_down_band_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("lw_down_band_rts_data"), 1, int(r.get("lw_down_band_rts_data").count()))),
      (r.get("lw_up_band_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("lw_up_band_rts_data"), 1, int(r.get("lw_up_band_rts_data").count()))),
      (r.get("lw_down_clear_band_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("lw_down_clear_band_rts_data"), 1, int(r.get("lw_down_clear_band_rts_data").count()))),
      (r.get("lw_up_clear_band_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("lw_up_clear_band_rts_data"), 1, int(r.get("lw_up_clear_band_rts_data").count()))),
      (r.get("lw_down_clear_surf_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("lw_down_clear_surf_rts_data"), 1, int(r.get("lw_down_clear_surf_rts_data").count()))),
      (r.get("lw_up_clear_surf_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("lw_up_clear_surf_rts_data"), 1, int(r.get("lw_up_clear_surf_rts_data").count()))),
      (r.get("lw_up_clear_toa_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("lw_up_clear_toa_rts_data"), 1, int(r.get("lw_up_clear_toa_rts_data").count()))),
      (r.get("lw_down_clean_surf_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("lw_down_clean_surf_rts_data"), 1, int(r.get("lw_down_clean_surf_rts_data").count()))),
      (r.get("lw_up_clean_surf_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("lw_up_clean_surf_rts_data"), 1, int(r.get("lw_up_clean_surf_rts_data").count()))),
      (r.get("lw_up_clean_toa_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("lw_up_clean_toa_rts_data"), 1, int(r.get("lw_up_clean_toa_rts_data").count()))),
      (r.get("lw_down_clear_clean_surf_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("lw_down_clear_clean_surf_rts_data"), 1, int(r.get("lw_down_clear_clean_surf_rts_data").count()))),
      (r.get("lw_up_clear_clean_surf_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("lw_up_clear_clean_surf_rts_data"), 1, int(r.get("lw_up_clear_clean_surf_rts_data").count()))),
      (r.get("lw_up_clear_clean_toa_rts_data").count() == 1 ? Fa<double, 1>() : Fa<double, 1>(r.r8("lw_up_clear_clean_toa_rts_data"), 1, int(r.get("lw_up_clear_clean_toa_rts_data").count()))),
      r.i4s("ndf_wtheta"),
      r.i4s("undf_wtheta"),
      r.i4("map_wtheta"),
      r.i4s("ndf_a1_lw_dn_sf_rs"),
      r.i4s("undf_a1_lw_dn_sf_rs"),
      r.i4("map_a1_lw_dn_sf_rs"),
      r.i4s("ndf_ads2_lw_up_tile_rts"),
      r.i4s("undf_ads2_lw_up_tile_rts"),
      r.i4("map_ads2_lw_up_tile_rts"),
      r.i4s("ndf_a6_t_lr_bs"),
      r.i4s("undf_a6_t_lr_bs"),
      r.i4("map_a6_t_lr_bs"),
      r.i4s("ndf_ads3_tile_lw_albedo"),
      r.i4s("undf_ads3_tile_lw_albedo"),
      r.i4("map_ads3_tile_lw_albedo"),
      r.i4s("ndf_ads4_aer_mix_ratio"),
      r.i4s("undf_ads4_aer_mix_ratio"),
      r.i4("map_ads4_aer_mix_ratio"),
      r.i4s("ndf_a5_ar_lw_an"),
      r.i4s("undf_a5_ar_lw_an"),
      r.i4("map_a5_ar_lw_an"),
      r.i4s("ndf_a7_lw_dn_bd_rs"),
      r.i4s("undf_a7_lw_dn_bd_rs"),
      r.i4("map_a7_lw_dn_bd_rs"));
}

}  // namespace

LFRIC_KCAP_KERNEL("lw", run);

}  // namespace lfric::physics
