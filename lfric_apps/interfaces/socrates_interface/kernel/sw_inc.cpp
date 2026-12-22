// sw_inc_kernel_mod (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "interfaces/socrates_interface/kernel/sw_inc.hpp"
#include "support/kcap.hpp"
#include "interfaces/socrates_interface/socrates_setup.hpp"
#include "interfaces/socrates_interface/modules/gas_calc_all_soc.hpp"

#include <Kokkos_Core.hpp>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "socrates/fio.hpp"
#include "interfaces/socrates_interface/modules/radiation_config_mod_all.hpp"
#include "interfaces/socrates_interface/modules/aerosol_config_mod_soc.hpp"
#include "interfaces/jules_interface/modules/jules_control_init_mod.hpp"
#include "interfaces/socrates_interface/modules/socrates_init_mod.hpp"
#include "socrates/modules/rad_pcf.hpp"
#include "interfaces/socrates_interface/modules/gas_calc_all_soc.hpp"
#include "interfaces/socrates_interface/modules/tuning_segments_mod_soc.hpp"
#include "socrates/socrates_runes.hpp"
#include "socrates/rad_device.hpp"
#include "interfaces/socrates_interface/kernel/sw_inc_device_gen.hpp"
#include "socrates/socrates_def_diag.hpp"

namespace lfric::physics {

// sw_inc_code (sw_inc_kernel_mod.f90 lines 215-635)
void sw_inc_code(int nlayers, int n_profile, double* sw_heating_rate_rts_p, double* sw_down_surf_rts_p, double* sw_direct_surf_rts_p, double* sw_down_blue_surf_rts_p, double* sw_direct_blue_surf_rts_p, double* sw_up_surf_rts_p, double* sw_up_toa_rts_p, double* sw_direct_toa_rts_p, double* sw_up_tile_rts_p, double* sw_up_blue_tile_rts_p, double* sw_heating_rate_rtsi_p, double* sw_down_surf_rtsi_p, double* sw_direct_surf_rtsi_p, double* sw_down_blue_surf_rtsi_p, double* sw_direct_blue_surf_rtsi_p, double* sw_up_surf_rtsi_p, double* sw_up_toa_rtsi_p, double* sw_direct_toa_rtsi_p, double* sw_up_tile_rtsi_p, double* sw_up_blue_tile_rtsi_p, double* rho_in_wth_p, double* pressure_in_wth_p, double* temperature_in_wth_p, double* d_mass_p, double* layer_heat_capacity_p, double* cos_zenith_angle_rts_p, double* lit_fraction_rts_p, double* stellar_irradiance_rts_p, double* orographic_correction_rts_p, double* h2o_p, double* co2_p, double* o3_p, double* n2o_p, double* co_p, double* ch4_p, double* o2_p, double* so2_p, double* nh3_p, double* n2_p, double* h2_p, double* he_p, double* hcn_p, double* cs_p, double* potassium_p, double* li_p, double* na_p, double* rb_p, double* tio_p, double* vo_p, double* mcl_p, double* mcf_p, double* n_ice_p, double* conv_frozen_number_p, double* conv_liquid_mmr_p, double* conv_frozen_mmr_p, double* radiative_cloud_fraction_p, double* radiative_conv_fraction_p, double* liquid_fraction_p, double* frozen_fraction_p, double* conv_liquid_fraction_p, double* conv_frozen_fraction_p, double* sigma_ml_p, double* sigma_mi_p, double* cloud_drop_no_conc_p, int* rand_seed_p, int* n_cloud_layer_p, double* tile_fraction_p, double* tile_swinc_direct_albedo_p, double* tile_swinc_diffuse_albedo_p, double* sulphuric_p, lg rad_this_tstep, int ndf_wth, int undf_wth, int* map_wth_p, int ndf_2d, int undf_2d, int* map_2d_p, int ndf_tile, int undf_tile, int* map_tile_p, int ndf_itile, int undf_itile, int* map_itile_p) {
  using radiation_config_mod_all::l_rayleigh_sw;
  using radiation_config_mod_all::i_cloud_ice_type_swinc;
  using radiation_config_mod_all::i_cloud_liq_type_swinc;
  using radiation_config_mod_all::cloud_vertical_decorr;
  using radiation_config_mod_all::constant_droplet_effective_radius;
  using radiation_config_mod_all::liu_aparam;
  using radiation_config_mod_all::liu_bparam;
  using aerosol_config_mod_soc::sulphuric_strat_climatology;
  using jules_control_init_mod::n_surf_tile;
  using socrates_init_mod::n_swinc_band;
  using socrates_init_mod::i_cloud_representation;
  using socrates_init_mod::i_overlap;
  using socrates_init_mod::i_inhom_inc;
  using socrates_init_mod::i_cloud_entrapment;
  using socrates_init_mod::i_drop_re;
  using socrates_init_mod::l_orog;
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
  using tuning_segments_mod_soc::sw_inc_seg_limit_size;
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
  Fa<double, 1> sw_heating_rate_rtsi(sw_heating_rate_rtsi_p, 1, undf_wth);
  Fa<double, 1> sw_down_surf_rtsi(sw_down_surf_rtsi_p, 1, undf_2d);
  Fa<double, 1> sw_direct_surf_rtsi(sw_direct_surf_rtsi_p, 1, undf_2d);
  Fa<double, 1> sw_down_blue_surf_rtsi(sw_down_blue_surf_rtsi_p, 1, undf_2d);
  Fa<double, 1> sw_direct_blue_surf_rtsi(sw_direct_blue_surf_rtsi_p, 1, undf_2d);
  Fa<double, 1> sw_up_surf_rtsi(sw_up_surf_rtsi_p, 1, undf_2d);
  Fa<double, 1> sw_up_toa_rtsi(sw_up_toa_rtsi_p, 1, undf_2d);
  Fa<double, 1> sw_direct_toa_rtsi(sw_direct_toa_rtsi_p, 1, undf_2d);
  Fa<double, 1> sw_up_tile_rtsi(sw_up_tile_rtsi_p, 1, undf_tile);
  Fa<double, 1> sw_up_blue_tile_rtsi(sw_up_blue_tile_rtsi_p, 1, undf_tile);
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
  Fa<double, 1> tile_swinc_direct_albedo(tile_swinc_direct_albedo_p, 1, undf_itile);
  Fa<double, 1> tile_swinc_diffuse_albedo(tile_swinc_diffuse_albedo_p, 1, undf_itile);
  Fa<double, 1> sulphuric(sulphuric_p, 1, undf_wth);
  Fa<int, 2> map_wth(map_wth_p, 1, ndf_wth, 1, n_profile);
  Fa<int, 2> map_2d(map_2d_p, 1, ndf_2d, 1, n_profile);
  Fa<int, 2> map_tile(map_tile_p, 1, ndf_tile, 1, n_profile);
  Fa<int, 2> map_itile(map_itile_p, 1, ndf_itile, 1, n_profile);
  [[maybe_unused]] int n_profile_list = uninit_value<int>();
  [[maybe_unused]] int n_profile_list_seg = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> unlit_list;
  [[maybe_unused]] Fal<int, 1> profile_list;
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int jj = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int kk = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] int wth_0 = uninit_value<int>();
  [[maybe_unused]] int wth_1 = uninit_value<int>();
  [[maybe_unused]] int wth_last = uninit_value<int>();
  [[maybe_unused]] int tile_1 = uninit_value<int>();
  [[maybe_unused]] int tile_last = uninit_value<int>();
  [[maybe_unused]] int itile_1 = uninit_value<int>();
  [[maybe_unused]] int itile_last = uninit_value<int>();
  [[maybe_unused]] int twod_1 = uninit_value<int>();
  [[maybe_unused]] int twod_last = uninit_value<int>();
  strdiag swinc_diag;
  [[maybe_unused]] int max_threads = uninit_value<int>();
  [[maybe_unused]] int soc_sw_inc_block = uninit_value<int>();
  [[maybe_unused]] int seg_start = uninit_value<int>();
  [[maybe_unused]] int seg_end = uninit_value<int>();
  [[maybe_unused]] int ncols_per_thread = uninit_value<int>();
  [[maybe_unused]] int nblocks = uninit_value<int>();
  wth_0 = map_wth(1, 1);
  wth_1 = (map_wth(1, 1) + 1);
  wth_last = ((map_wth(1, 1) + (n_profile * ((nlayers + 1)))) - 1);
  tile_1 = map_tile(1, 1);
  tile_last = ((map_tile(1, 1) + (n_profile * n_surf_tile)) - 1);
  itile_1 = map_itile(1, 1);
  itile_last = ((map_itile(1, 1) + ((n_profile * n_swinc_band) * n_surf_tile)) - 1);
  twod_1 = map_2d(1, 1);
  twod_last = ((map_2d(1, 1) + n_profile) - 1);
  {
    const auto _v8 = fview(lit_fraction_rts.sec<1>(RG(twod_1, twod_last, 1)));
    std::vector<int> _pk;
    for (int _i1 = 1; _i1 <= _v8.ext[0]; ++_i1) if ((_v8.at(_i1) <= 0.0)) _pk.push_back(_i1);
    unlit_list.allocate(1, int(_pk.size()));
    for (std::size_t _q = 0; _q < _pk.size(); ++_q) unlit_list(int(_q) + 1) = _pk[_q];
  }
  if (rad_this_tstep) {
    swinc_diag.heating_rate.point(Fa<double, 2>(sw_heating_rate_rtsi.sec<1>(RG(wth_0, wth_last, 1)).p, 0, nlayers, 1, n_profile));
    swinc_diag.flux_up_tile.point(Fa<double, 2>(sw_up_tile_rtsi.sec<1>(RG(tile_1, tile_last, 1)).p, 1, n_surf_tile, 1, n_profile));
    swinc_diag.flux_up_blue_tile.point(Fa<double, 2>(sw_up_blue_tile_rtsi.sec<1>(RG(tile_1, tile_last, 1)).p, 1, n_surf_tile, 1, n_profile));
    swinc_diag.flux_direct_blue_surf.point(Fa<double, 1>(sw_direct_blue_surf_rtsi.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
    swinc_diag.flux_down_blue_surf.point(Fa<double, 1>(sw_down_blue_surf_rtsi.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
    swinc_diag.flux_down_surf.point(Fa<double, 1>(sw_down_surf_rtsi.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
    swinc_diag.flux_up_surf.point(Fa<double, 1>(sw_up_surf_rtsi.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
    swinc_diag.flux_direct_surf.point(Fa<double, 1>(sw_direct_surf_rtsi.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
    swinc_diag.flux_up_toa.point(Fa<double, 1>(sw_up_toa_rtsi.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
    swinc_diag.flux_direct_toa.point(Fa<double, 1>(sw_direct_toa_rtsi.sec<1>(RG(twod_1, twod_last, 1)).p, 1, n_profile));
  } else {
    swinc_diag.heating_rate.allocate(0, nlayers, 1, n_profile);
    swinc_diag.flux_up_tile.allocate(1, n_surf_tile, 1, n_profile);
    swinc_diag.flux_up_blue_tile.allocate(1, n_surf_tile, 1, n_profile);
    swinc_diag.flux_direct_blue_surf.allocate(1, n_profile);
    swinc_diag.flux_down_blue_surf.allocate(1, n_profile);
    swinc_diag.flux_down_surf.allocate(1, n_profile);
    swinc_diag.flux_up_surf.allocate(1, n_profile);
    swinc_diag.flux_direct_surf.allocate(1, n_profile);
    swinc_diag.flux_up_toa.allocate(1, n_profile);
    swinc_diag.flux_direct_toa.allocate(1, n_profile);
  }
  {
    for (int _i9 = swinc_diag.heating_rate.lbound(1); _i9 <= swinc_diag.heating_rate.ubound(1); ++_i9)
      for (int _i10 = 1; _i10 <= unlit_list.ext[0]; ++_i10)
        swinc_diag.heating_rate(_i9, unlit_list.at(_i10)) = 0.0;
  }
  {
    for (int _i11 = swinc_diag.flux_up_tile.lbound(1); _i11 <= swinc_diag.flux_up_tile.ubound(1); ++_i11)
      for (int _i12 = 1; _i12 <= unlit_list.ext[0]; ++_i12)
        swinc_diag.flux_up_tile(_i11, unlit_list.at(_i12)) = 0.0;
  }
  {
    for (int _i13 = swinc_diag.flux_up_blue_tile.lbound(1); _i13 <= swinc_diag.flux_up_blue_tile.ubound(1); ++_i13)
      for (int _i14 = 1; _i14 <= unlit_list.ext[0]; ++_i14)
        swinc_diag.flux_up_blue_tile(_i13, unlit_list.at(_i14)) = 0.0;
  }
  {
    for (int _i15 = 1; _i15 <= unlit_list.ext[0]; ++_i15)
      swinc_diag.flux_direct_blue_surf(unlit_list.at(_i15)) = 0.0;
  }
  {
    for (int _i16 = 1; _i16 <= unlit_list.ext[0]; ++_i16)
      swinc_diag.flux_down_blue_surf(unlit_list.at(_i16)) = 0.0;
  }
  {
    for (int _i17 = 1; _i17 <= unlit_list.ext[0]; ++_i17)
      swinc_diag.flux_down_surf(unlit_list.at(_i17)) = 0.0;
  }
  {
    for (int _i18 = 1; _i18 <= unlit_list.ext[0]; ++_i18)
      swinc_diag.flux_up_surf(unlit_list.at(_i18)) = 0.0;
  }
  {
    for (int _i19 = 1; _i19 <= unlit_list.ext[0]; ++_i19)
      swinc_diag.flux_direct_surf(unlit_list.at(_i19)) = 0.0;
  }
  {
    for (int _i20 = 1; _i20 <= unlit_list.ext[0]; ++_i20)
      swinc_diag.flux_up_toa(unlit_list.at(_i20)) = 0.0;
  }
  {
    for (int _i21 = 1; _i21 <= unlit_list.ext[0]; ++_i21)
      swinc_diag.flux_direct_toa(unlit_list.at(_i21)) = 0.0;
  }
  // the opt-in device path (LFRIC_RAD_DEVICE, socrates/rad_device.hpp): the same columns through the same steps, together
  const bool on_device = rad_dev::enabled(i_cloud_representation, i_inhom_inc);
  if (on_device) {
    const auto lit = fview(lit_fraction_rts.sec<1>(RG(twod_1, twod_last, 1)));
    std::vector<rad_dev::Segment> segments =
        rad_dev::make_segments(n_cloud_layer.sec<1>(RG(twod_1, twod_last, 1)), nlayers, [&](const int l) { return lit.at(l) > 0.0; });
    rad_dev::run(segments, [&](rad_dev::Segment& segment, rad_dev::RunesDev& state) {
      int& k = segment.n_cloud_layer;
      const Fal<int, 1>& profile_list = segment.profile_list;
      const int seg_start = 1, seg_end = profile_list.ext[0], n_profile_list_seg = seg_end;
      state.begin(LFRIC_SW_INC_RUNES_ARGS);
    });
  }
  // (!$ max_threads = omp_get_max_threads(): the host threads)
  max_threads = Kokkos::DefaultHostExecutionSpace().concurrency();
  { const int _e22 = on_device ? -1 : nlayers;  // (no segment left for the host)
  for (k = 0; k <= _e22; ++k) {
    {
      const auto _v30 = fview(lit_fraction_rts.sec<1>(RG(twod_1, twod_last, 1)));
      const auto _v31 = fview(n_cloud_layer.sec<1>(RG(twod_1, twod_last, 1)));
      std::vector<int> _pk;
      for (int _i23 = 1; _i23 <= _v30.ext[0]; ++_i23) if (((_v30.at(_i23) > 0.0) && (_v31.at(_i23) == k))) _pk.push_back(_i23);
      profile_list.allocate(1, int(_pk.size()));
      for (std::size_t _q = 0; _q < _pk.size(); ++_q) profile_list(int(_q) + 1) = _pk[_q];
    }
    n_profile_list = fsize(profile_list);
    if ((n_profile_list > 0)) {
      ncols_per_thread = static_cast<int>(std::ceil((static_cast<double>(n_profile_list) / static_cast<double>(max_threads))));
      nblocks = (static_cast<int>(std::ceil((static_cast<double>(ncols_per_thread) / static_cast<double>(sw_inc_seg_limit_size)))) * max_threads);
      soc_sw_inc_block = static_cast<int>(std::ceil((static_cast<double>(n_profile_list) / static_cast<double>(nblocks))));
      { const int _e32 = n_profile_list; const int _s33 = soc_sw_inc_block;
      // the segments in parallel ($OMP do SCHEDULE(STATIC); seg_start, seg_end and n_profile_list_seg private)
      std::vector<int> seg_starts;
      for (ll = 1; _s33 > 0 ? ll <= _e32 : ll >= _e32; ll += _s33) seg_starts.push_back(ll);
      Kokkos::parallel_for("sw_inc_segments", Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(0, int(seg_starts.size())),
                           [&](const int iseg) {
        int seg_start, seg_end, n_profile_list_seg;
        seg_start = seg_starts[iseg];
        if (((((seg_start + soc_sw_inc_block)) - 1) >= n_profile_list)) {
          seg_end = n_profile_list;
          n_profile_list_seg = (((seg_end - seg_start)) + 1);
        } else {
          seg_end = (((seg_start + soc_sw_inc_block)) - 1);
          n_profile_list_seg = soc_sw_inc_block;
        }
        runes(n_profile_list_seg, nlayers, swinc_diag, nullptr, tmpaddr(std::string("swinc")), nullptr, profile_list.sec<1>(RG(seg_start, seg_end, 1)), tmpaddr(static_cast<int>((nlayers + 1))), nullptr, &k, nullptr, nullptr, tmpaddr(static_cast<int>(n_surf_tile)), nullptr, Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), pressure_in_wth.sec<1>(RG(wth_1, wth_last, 1)), temperature_in_wth.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), d_mass.sec<1>(RG(wth_1, wth_last, 1)), rho_in_wth.sec<1>(RG(wth_1, wth_last, 1)), h2o.sec<1>(RG(wth_1, wth_last, 1)), co2.sec<1>(RG(wth_1, wth_last, 1)), o3.sec<1>(RG(wth_1, wth_last, 1)), n2o.sec<1>(RG(wth_1, wth_last, 1)), co.sec<1>(RG(wth_1, wth_last, 1)), ch4.sec<1>(RG(wth_1, wth_last, 1)), o2.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), so2.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), nh3.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), n2.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), tio.sec<1>(RG(wth_1, wth_last, 1)), vo.sec<1>(RG(wth_1, wth_last, 1)), h2.sec<1>(RG(wth_1, wth_last, 1)), he.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), na.sec<1>(RG(wth_1, wth_last, 1)), potassium.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), li.sec<1>(RG(wth_1, wth_last, 1)), rb.sec<1>(RG(wth_1, wth_last, 1)), cs.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), hcn.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), tmpaddr(static_cast<double>(h2o_mix_ratio_now)), tmpaddr(static_cast<double>(co2_mix_ratio_now)), tmpaddr(static_cast<double>(o3_mix_ratio_now)), tmpaddr(static_cast<double>(n2o_mix_ratio_now)), tmpaddr(static_cast<double>(co_mix_ratio_now)), tmpaddr(static_cast<double>(ch4_mix_ratio_now)), tmpaddr(static_cast<double>(o2_mix_ratio_now)), nullptr, tmpaddr(static_cast<double>(so2_mix_ratio_now)), nullptr, tmpaddr(static_cast<double>(nh3_mix_ratio_now)), nullptr, tmpaddr(static_cast<double>(n2_mix_ratio_now)), tmpaddr(static_cast<double>(cfc11_mix_ratio_now)), tmpaddr(static_cast<double>(cfc12_mix_ratio_now)), tmpaddr(static_cast<double>(cfc113_mix_ratio_now)), tmpaddr(static_cast<double>(hcfc22_mix_ratio_now)), nullptr, tmpaddr(static_cast<double>(hfc134a_mix_ratio_now)), nullptr, tmpaddr(static_cast<double>(tio_mix_ratio_now)), tmpaddr(static_cast<double>(vo_mix_ratio_now)), tmpaddr(static_cast<double>(h2_mix_ratio_now)), tmpaddr(static_cast<double>(he_mix_ratio_now)), nullptr, tmpaddr(static_cast<double>(na_mix_ratio_now)), tmpaddr(static_cast<double>(k_mix_ratio_now)), nullptr, nullptr, tmpaddr(static_cast<double>(li_mix_ratio_now)), tmpaddr(static_cast<double>(rb_mix_ratio_now)), tmpaddr(static_cast<double>(cs_mix_ratio_now)), nullptr, nullptr, tmpaddr(static_cast<double>(hcn_mix_ratio_now)), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, tmpaddr(static_cast<lg>(h2o_well_mixed)), tmpaddr(static_cast<lg>(co2_well_mixed)), tmpaddr(static_cast<lg>(o3_well_mixed)), tmpaddr(static_cast<lg>(n2o_well_mixed)), tmpaddr(static_cast<lg>(co_well_mixed)), tmpaddr(static_cast<lg>(ch4_well_mixed)), tmpaddr(static_cast<lg>(o2_well_mixed)), nullptr, tmpaddr(static_cast<lg>(so2_well_mixed)), nullptr, tmpaddr(static_cast<lg>(nh3_well_mixed)), nullptr, tmpaddr(static_cast<lg>(n2_well_mixed)), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, tmpaddr(static_cast<lg>(tio_well_mixed)), tmpaddr(static_cast<lg>(vo_well_mixed)), tmpaddr(static_cast<lg>(h2_well_mixed)), tmpaddr(static_cast<lg>(he_well_mixed)), nullptr, tmpaddr(static_cast<lg>(na_well_mixed)), tmpaddr(static_cast<lg>(k_well_mixed)), nullptr, nullptr, tmpaddr(static_cast<lg>(li_well_mixed)), tmpaddr(static_cast<lg>(rb_well_mixed)), tmpaddr(static_cast<lg>(cs_well_mixed)), nullptr, nullptr, tmpaddr(static_cast<lg>(hcn_well_mixed)), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, Fa<double, 1>(), Fa<double, 2>(), Fa<double, 1>(), cos_zenith_angle_rts.sec<1>(RG(twod_1, twod_last, 1)), stellar_irradiance_rts.sec<1>(RG(twod_1, twod_last, 1)), tmpaddr(static_cast<lg>(l_orog)), orographic_correction_rts.sec<1>(RG(twod_1, twod_last, 1)), nullptr, nullptr, Fa<double, 2>(), Fa<double, 2>(), Fa<double, 1>(), Fa<double, 1>(), nullptr, Fa<lg, 1>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 3>(), Fa<double, 3>(), Fa<double, 3>(), tile_fraction.sec<1>(RG(tile_1, tile_last, 1)), Fa<double, 1>(), Fa<double, 1>(), tile_swinc_diffuse_albedo.sec<1>(RG(itile_1, itile_last, 1)), tile_swinc_direct_albedo.sec<1>(RG(itile_1, itile_last, 1)), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), radiative_cloud_fraction.sec<1>(RG(wth_1, wth_last, 1)), radiative_conv_fraction.sec<1>(RG(wth_1, wth_last, 1)), liquid_fraction.sec<1>(RG(wth_1, wth_last, 1)), frozen_fraction.sec<1>(RG(wth_1, wth_last, 1)), conv_liquid_fraction.sec<1>(RG(wth_1, wth_last, 1)), conv_frozen_fraction.sec<1>(RG(wth_1, wth_last, 1)), mcl.sec<1>(RG(wth_1, wth_last, 1)), mcf.sec<1>(RG(wth_1, wth_last, 1)), conv_liquid_mmr.sec<1>(RG(wth_1, wth_last, 1)), conv_frozen_mmr.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), sigma_ml.sec<1>(RG(wth_1, wth_last, 1)), sigma_mi.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), cloud_drop_no_conc.sec<1>(RG(wth_1, wth_last, 1)), n_ice.sec<1>(RG(wth_1, wth_last, 1)), cloud_drop_no_conc.sec<1>(RG(wth_1, wth_last, 1)), conv_frozen_number.sec<1>(RG(wth_1, wth_last, 1)), tmpaddr(static_cast<double>(constant_droplet_effective_radius)), tmpaddr(static_cast<double>(constant_droplet_effective_radius)), tmpaddr(static_cast<double>(cloud_vertical_decorr)), tmpaddr(static_cast<double>(cloud_vertical_decorr)), nullptr, tmpaddr(static_cast<double>(liu_aparam)), tmpaddr(static_cast<double>(liu_bparam)), Fa<double, 2>(), layer_heat_capacity.sec<1>(RG(wth_1, wth_last, 1)), tmpaddr(static_cast<int>(ip_source_illuminate)), nullptr, nullptr, tmpaddr(static_cast<int>(i_cloud_representation)), tmpaddr(static_cast<int>(i_overlap)), tmpaddr(static_cast<int>(i_inhom_inc)), tmpaddr(static_cast<int>(i_cloud_entrapment)), nullptr, tmpaddr(static_cast<int>(i_cloud_liq_type_swinc)), tmpaddr(static_cast<int>(i_cloud_liq_type_swinc)), tmpaddr(static_cast<int>(i_cloud_ice_type_swinc)), tmpaddr(static_cast<int>(i_cloud_ice_type_swinc)), tmpaddr(static_cast<int>(i_drop_re)), rand_seed.sec<1>(RG(twod_1, twod_last, 1)), tmpaddr(static_cast<lg>(l_rayleigh_sw)), tmpaddr(static_cast<lg>(true)), nullptr, Fa<double, 3>(), Fa<double, 4>(), Fa<double, 4>(), Fa<double, 4>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), tmpaddr(static_cast<lg>(sulphuric_strat_climatology)), Fa<double, 2>(), sulphuric.sec<1>(RG(wth_1, wth_last, 1)), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), tmpaddr(static_cast<lg>(true)), tmpaddr(static_cast<lg>(true)), nullptr, nullptr);
      }); }
    }
  } }
  if ((!rad_this_tstep)) {
    ll = (twod_1 - 1);
    kk = (wth_0 - 1);
    jj = (tile_1 - 1);
    { const int _e34 = n_profile;
    for (l = 1; l <= _e34; ++l) {
      ll = (ll + 1);
      { const int _e35 = nlayers;
      for (k = 0; k <= _e35; ++k) {
        kk = (kk + 1);
        sw_heating_rate_rts(kk) = fmax2(0.0, ((sw_heating_rate_rts(kk) - sw_heating_rate_rtsi(kk)) + swinc_diag.heating_rate(k, l)));
      } }
      { const int _e36 = n_surf_tile;
      for (j = 1; j <= _e36; ++j) {
        jj = (jj + 1);
        sw_up_tile_rts(jj) = fmax2(0.0, ((sw_up_tile_rts(jj) - sw_up_tile_rtsi(jj)) + swinc_diag.flux_up_tile(j, l)));
        sw_up_blue_tile_rts(jj) = fmax2(0.0, ((sw_up_blue_tile_rts(jj) - sw_up_blue_tile_rtsi(jj)) + swinc_diag.flux_up_blue_tile(j, l)));
      } }
      sw_direct_blue_surf_rts(ll) = fmax2(0.0, ((sw_direct_blue_surf_rts(ll) - sw_direct_blue_surf_rtsi(ll)) + swinc_diag.flux_direct_blue_surf(l)));
      sw_down_blue_surf_rts(ll) = fmax2(0.0, ((sw_down_blue_surf_rts(ll) - sw_down_blue_surf_rtsi(ll)) + swinc_diag.flux_down_blue_surf(l)));
      sw_direct_surf_rts(ll) = fmax2(0.0, ((sw_direct_surf_rts(ll) - sw_direct_surf_rtsi(ll)) + swinc_diag.flux_direct_surf(l)));
      sw_down_surf_rts(ll) = fmax2(0.0, ((sw_down_surf_rts(ll) - sw_down_surf_rtsi(ll)) + swinc_diag.flux_down_surf(l)));
      sw_up_surf_rts(ll) = fmax2(0.0, ((sw_up_surf_rts(ll) - sw_up_surf_rtsi(ll)) + swinc_diag.flux_up_surf(l)));
      sw_direct_toa_rts(ll) = fmax2(0.0, ((sw_direct_toa_rts(ll) - sw_direct_toa_rtsi(ll)) + swinc_diag.flux_direct_toa(l)));
      sw_up_toa_rts(ll) = fmax2(0.0, ((sw_up_toa_rts(ll) - sw_up_toa_rtsi(ll)) + swinc_diag.flux_up_toa(l)));
    } }
    swinc_diag.flux_direct_toa.deallocate();
    swinc_diag.flux_up_toa.deallocate();
    swinc_diag.flux_direct_surf.deallocate();
    swinc_diag.flux_up_surf.deallocate();
    swinc_diag.flux_down_surf.deallocate();
    swinc_diag.flux_down_blue_surf.deallocate();
    swinc_diag.flux_direct_blue_surf.deallocate();
    swinc_diag.flux_up_blue_tile.deallocate();
    swinc_diag.flux_up_tile.deallocate();
    swinc_diag.heating_rate.deallocate();
  }
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  socrates_setup::init(ctx.config, r.i4s("ncell_2d_no_halos"));
  // The model date is not tracked here: only gases constant in time are supported.
  if (gas_calc_all_soc::any_time_varying())
    throw std::runtime_error("sw_inc: time-varying radiative gases not ported (needs the model date)");
  socrates_setup::gas_now(ctx.config, 0.0);
  sw_inc_code(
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
      r.r8("sw_heating_rate_rtsi_data"),
      r.r8("sw_down_surf_rtsi_data"),
      r.r8("sw_direct_surf_rtsi_data"),
      r.r8("sw_down_blue_surf_rtsi_data"),
      r.r8("sw_direct_blue_surf_rtsi_data"),
      r.r8("sw_up_surf_rtsi_data"),
      r.r8("sw_up_toa_rtsi_data"),
      r.r8("sw_direct_toa_rtsi_data"),
      r.r8("sw_up_tile_rtsi_data"),
      r.r8("sw_up_blue_tile_rtsi_data"),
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
      r.r8("tile_swinc_direct_albedo_data"),
      r.r8("tile_swinc_diffuse_albedo_data"),
      r.r8("sulphuric_data"),
      r.l4s("rad_this_tstep"),
      r.i4s("ndf_wtheta"),
      r.i4s("undf_wtheta"),
      r.i4("map_wtheta"),
      r.i4s("ndf_a1_sw_dn_sf_rs"),
      r.i4s("undf_a1_sw_dn_sf_rs"),
      r.i4("map_a1_sw_dn_sf_rs"),
      r.i4s("ndf_ads2_sw_up_tile_rts"),
      r.i4s("undf_ads2_sw_up_tile_rts"),
      r.i4("map_ads2_sw_up_tile_rts"),
      r.i4s("ndf_a7_te_sc_dt_ao"),
      r.i4s("undf_a7_te_sc_dt_ao"),
      r.i4("map_a7_te_sc_dt_ao"));
}

}  // namespace

LFRIC_KCAP_KERNEL("sw_inc", run);

}  // namespace lfric::physics
