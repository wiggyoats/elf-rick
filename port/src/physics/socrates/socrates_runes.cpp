// socrates_runes (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/socrates_runes.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/socrates_set_spectrum.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/socrates_set_control.hpp"
#include "physics/socrates/socrates_set_dimen.hpp"
#include "physics/socrates/socrates_set_atm.hpp"
#include "physics/socrates/socrates_set_bound.hpp"
#include "physics/socrates/socrates_set_cld.hpp"
#include "physics/socrates/socrates_set_cld_dim.hpp"
#include "physics/socrates/socrates_set_cld_mcica.hpp"
#include "physics/socrates/socrates_set_aer.hpp"
#include "physics/socrates/radiance_calc.hpp"
#include "physics/socrates/socrates_set_diag.hpp"
#include "physics/socrates/def_out.hpp"
#include "physics/socrates/def_aer.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/socrates_def_diag.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_mcica.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// runes (socrates_runes.f90 lines 58-1090)
void runes(int n_profile, int n_layer, strdiag& diag, strspecdata* spectrum_p, std::string* spectrum_name_p, strmcica* mcica_data_p, Fa<int, 1> profile_list_a, int* n_layer_stride_p, int* n_level_stride_p, int* n_cloud_layer_p, int* n_aer_mode_p, int* n_aer_layer_p, int* n_tile_p, int* n_subcol_gen_p, Fa<double, 2> p_layer_a, Fa<double, 2> t_layer_a, Fa<double, 2> p_level_a, Fa<double, 2> t_level_a, Fa<double, 2> r_layer_a, Fa<double, 2> r_level_a, Fa<double, 2> mass_a, Fa<double, 2> density_a, Fa<double, 2> h2o_a, Fa<double, 2> co2_a, Fa<double, 2> o3_a, Fa<double, 2> n2o_a, Fa<double, 2> co_a, Fa<double, 2> ch4_a, Fa<double, 2> o2_a, Fa<double, 2> no_a, Fa<double, 2> so2_a, Fa<double, 2> no2_a, Fa<double, 2> nh3_a, Fa<double, 2> hno3_a, Fa<double, 2> n2_a, Fa<double, 2> cfc11_a, Fa<double, 2> cfc12_a, Fa<double, 2> cfc113_a, Fa<double, 2> hcfc22_a, Fa<double, 2> hfc125_a, Fa<double, 2> hfc134a_a, Fa<double, 2> cfc114_a, Fa<double, 2> tio_a, Fa<double, 2> vo_a, Fa<double, 2> h2_a, Fa<double, 2> he_a, Fa<double, 2> ocs_a, Fa<double, 2> na_a, Fa<double, 2> k_a, Fa<double, 2> feh_a, Fa<double, 2> crh_a, Fa<double, 2> li_a, Fa<double, 2> rb_a, Fa<double, 2> cs_a, Fa<double, 2> ph3_a, Fa<double, 2> c2h2_a, Fa<double, 2> hcn_a, Fa<double, 2> h2s_a, Fa<double, 2> ar_a, Fa<double, 2> o_a, Fa<double, 2> n_a, Fa<double, 2> no3_a, Fa<double, 2> n2o5_a, Fa<double, 2> hono_a, Fa<double, 2> ho2no2_a, Fa<double, 2> h2o2_a, Fa<double, 2> c2h6_a, Fa<double, 2> ch3_a, Fa<double, 2> h2co_a, Fa<double, 2> ho2_a, Fa<double, 2> hdo_a, Fa<double, 2> hcl_a, Fa<double, 2> hf_a, Fa<double, 2> cosso_a, Fa<double, 2> tosso_a, Fa<double, 2> yosos_a, Fa<double, 2> ch3cho_a, Fa<double, 2> ch3ooh_a, Fa<double, 2> ch3coch3_a, Fa<double, 2> ch3cocho_a, Fa<double, 2> chocho_a, Fa<double, 2> c2h5cho_a, Fa<double, 2> hoch2cho_a, Fa<double, 2> c2h5coch3_a, Fa<double, 2> mvk_a, Fa<double, 2> macr_a, Fa<double, 2> pan_a, Fa<double, 2> ch3ono2_a, Fa<double, 1> p_layer_1d_a, Fa<double, 1> t_layer_1d_a, Fa<double, 1> p_level_1d_a, Fa<double, 1> t_level_1d_a, Fa<double, 1> r_layer_1d_a, Fa<double, 1> r_level_1d_a, Fa<double, 1> mass_1d_a, Fa<double, 1> density_1d_a, Fa<double, 1> h2o_1d_a, Fa<double, 1> co2_1d_a, Fa<double, 1> o3_1d_a, Fa<double, 1> n2o_1d_a, Fa<double, 1> co_1d_a, Fa<double, 1> ch4_1d_a, Fa<double, 1> o2_1d_a, Fa<double, 1> no_1d_a, Fa<double, 1> so2_1d_a, Fa<double, 1> no2_1d_a, Fa<double, 1> nh3_1d_a, Fa<double, 1> hno3_1d_a, Fa<double, 1> n2_1d_a, Fa<double, 1> cfc11_1d_a, Fa<double, 1> cfc12_1d_a, Fa<double, 1> cfc113_1d_a, Fa<double, 1> hcfc22_1d_a, Fa<double, 1> hfc125_1d_a, Fa<double, 1> hfc134a_1d_a, Fa<double, 1> cfc114_1d_a, Fa<double, 1> tio_1d_a, Fa<double, 1> vo_1d_a, Fa<double, 1> h2_1d_a, Fa<double, 1> he_1d_a, Fa<double, 1> ocs_1d_a, Fa<double, 1> na_1d_a, Fa<double, 1> k_1d_a, Fa<double, 1> feh_1d_a, Fa<double, 1> crh_1d_a, Fa<double, 1> li_1d_a, Fa<double, 1> rb_1d_a, Fa<double, 1> cs_1d_a, Fa<double, 1> ph3_1d_a, Fa<double, 1> c2h2_1d_a, Fa<double, 1> hcn_1d_a, Fa<double, 1> h2s_1d_a, Fa<double, 1> ar_1d_a, Fa<double, 1> o_1d_a, Fa<double, 1> n_1d_a, Fa<double, 1> no3_1d_a, Fa<double, 1> n2o5_1d_a, Fa<double, 1> hono_1d_a, Fa<double, 1> ho2no2_1d_a, Fa<double, 1> h2o2_1d_a, Fa<double, 1> c2h6_1d_a, Fa<double, 1> ch3_1d_a, Fa<double, 1> h2co_1d_a, Fa<double, 1> ho2_1d_a, Fa<double, 1> hdo_1d_a, Fa<double, 1> hcl_1d_a, Fa<double, 1> hf_1d_a, Fa<double, 1> cosso_1d_a, Fa<double, 1> tosso_1d_a, Fa<double, 1> yosos_1d_a, Fa<double, 1> ch3cho_1d_a, Fa<double, 1> ch3ooh_1d_a, Fa<double, 1> ch3coch3_1d_a, Fa<double, 1> ch3cocho_1d_a, Fa<double, 1> chocho_1d_a, Fa<double, 1> c2h5cho_1d_a, Fa<double, 1> hoch2cho_1d_a, Fa<double, 1> c2h5coch3_1d_a, Fa<double, 1> mvk_1d_a, Fa<double, 1> macr_1d_a, Fa<double, 1> pan_1d_a, Fa<double, 1> ch3ono2_1d_a, double* h2o_mix_ratio_p, double* co2_mix_ratio_p, double* o3_mix_ratio_p, double* n2o_mix_ratio_p, double* co_mix_ratio_p, double* ch4_mix_ratio_p, double* o2_mix_ratio_p, double* no_mix_ratio_p, double* so2_mix_ratio_p, double* no2_mix_ratio_p, double* nh3_mix_ratio_p, double* hno3_mix_ratio_p, double* n2_mix_ratio_p, double* cfc11_mix_ratio_p, double* cfc12_mix_ratio_p, double* cfc113_mix_ratio_p, double* hcfc22_mix_ratio_p, double* hfc125_mix_ratio_p, double* hfc134a_mix_ratio_p, double* cfc114_mix_ratio_p, double* tio_mix_ratio_p, double* vo_mix_ratio_p, double* h2_mix_ratio_p, double* he_mix_ratio_p, double* ocs_mix_ratio_p, double* na_mix_ratio_p, double* k_mix_ratio_p, double* feh_mix_ratio_p, double* crh_mix_ratio_p, double* li_mix_ratio_p, double* rb_mix_ratio_p, double* cs_mix_ratio_p, double* ph3_mix_ratio_p, double* c2h2_mix_ratio_p, double* hcn_mix_ratio_p, double* h2s_mix_ratio_p, double* ar_mix_ratio_p, double* o_mix_ratio_p, double* n_mix_ratio_p, double* no3_mix_ratio_p, double* n2o5_mix_ratio_p, double* hono_mix_ratio_p, double* ho2no2_mix_ratio_p, double* h2o2_mix_ratio_p, double* c2h6_mix_ratio_p, double* ch3_mix_ratio_p, double* h2co_mix_ratio_p, double* ho2_mix_ratio_p, double* hdo_mix_ratio_p, double* hcl_mix_ratio_p, double* hf_mix_ratio_p, double* cosso_mix_ratio_p, double* tosso_mix_ratio_p, double* yosos_mix_ratio_p, double* ch3cho_mix_ratio_p, double* ch3ooh_mix_ratio_p, double* ch3coch3_mix_ratio_p, double* ch3cocho_mix_ratio_p, double* chocho_mix_ratio_p, double* c2h5cho_mix_ratio_p, double* hoch2cho_mix_ratio_p, double* c2h5coch3_mix_ratio_p, double* mvk_mix_ratio_p, double* macr_mix_ratio_p, double* pan_mix_ratio_p, double* ch3ono2_mix_ratio_p, lg* l_h2o_well_mixed_p, lg* l_co2_well_mixed_p, lg* l_o3_well_mixed_p, lg* l_n2o_well_mixed_p, lg* l_co_well_mixed_p, lg* l_ch4_well_mixed_p, lg* l_o2_well_mixed_p, lg* l_no_well_mixed_p, lg* l_so2_well_mixed_p, lg* l_no2_well_mixed_p, lg* l_nh3_well_mixed_p, lg* l_hno3_well_mixed_p, lg* l_n2_well_mixed_p, lg* l_cfc11_well_mixed_p, lg* l_cfc12_well_mixed_p, lg* l_cfc113_well_mixed_p, lg* l_hcfc22_well_mixed_p, lg* l_hfc125_well_mixed_p, lg* l_hfc134a_well_mixed_p, lg* l_cfc114_well_mixed_p, lg* l_tio_well_mixed_p, lg* l_vo_well_mixed_p, lg* l_h2_well_mixed_p, lg* l_he_well_mixed_p, lg* l_ocs_well_mixed_p, lg* l_na_well_mixed_p, lg* l_k_well_mixed_p, lg* l_feh_well_mixed_p, lg* l_crh_well_mixed_p, lg* l_li_well_mixed_p, lg* l_rb_well_mixed_p, lg* l_cs_well_mixed_p, lg* l_ph3_well_mixed_p, lg* l_c2h2_well_mixed_p, lg* l_hcn_well_mixed_p, lg* l_h2s_well_mixed_p, lg* l_ar_well_mixed_p, lg* l_o_well_mixed_p, lg* l_n_well_mixed_p, lg* l_no3_well_mixed_p, lg* l_n2o5_well_mixed_p, lg* l_hono_well_mixed_p, lg* l_ho2no2_well_mixed_p, lg* l_h2o2_well_mixed_p, lg* l_c2h6_well_mixed_p, lg* l_ch3_well_mixed_p, lg* l_h2co_well_mixed_p, lg* l_ho2_well_mixed_p, lg* l_hdo_well_mixed_p, lg* l_hcl_well_mixed_p, lg* l_hf_well_mixed_p, lg* l_cosso_well_mixed_p, lg* l_tosso_well_mixed_p, lg* l_yosos_well_mixed_p, lg* l_ch3cho_well_mixed_p, lg* l_ch3ooh_well_mixed_p, lg* l_ch3coch3_well_mixed_p, lg* l_ch3cocho_well_mixed_p, lg* l_chocho_well_mixed_p, lg* l_c2h5cho_well_mixed_p, lg* l_hoch2cho_well_mixed_p, lg* l_c2h5coch3_well_mixed_p, lg* l_mvk_well_mixed_p, lg* l_macr_well_mixed_p, lg* l_pan_well_mixed_p, lg* l_ch3ono2_well_mixed_p, lg* l_flux_ground_p, Fa<double, 1> t_ground_a, Fa<double, 2> flux_ground_a, Fa<double, 1> flux_ground_1d_a, Fa<double, 1> cos_zenith_angle_a, Fa<double, 1> solar_irrad_a, lg* l_orog_p, Fa<double, 1> orog_corr_a, lg* l_grey_albedo_p, double* grey_albedo_p, Fa<double, 2> albedo_diff_a, Fa<double, 2> albedo_dir_a, Fa<double, 1> albedo_diff_1d_a, Fa<double, 1> albedo_dir_1d_a, lg* l_tile_p, Fa<lg, 1> l_flux_tile_a, Fa<double, 2> frac_tile_a, Fa<double, 2> t_tile_a, Fa<double, 3> flux_tile_a, Fa<double, 3> albedo_diff_tile_a, Fa<double, 3> albedo_dir_tile_a, Fa<double, 1> frac_tile_1d_a, Fa<double, 1> t_tile_1d_a, Fa<double, 1> flux_tile_1d_a, Fa<double, 1> albedo_diff_tile_1d_a, Fa<double, 1> albedo_dir_tile_1d_a, Fa<double, 2> cloud_frac_a, Fa<double, 2> conv_frac_a, Fa<double, 2> liq_frac_a, Fa<double, 2> ice_frac_a, Fa<double, 2> liq_conv_frac_a, Fa<double, 2> ice_conv_frac_a, Fa<double, 2> liq_mmr_a, Fa<double, 2> ice_mmr_a, Fa<double, 2> liq_conv_mmr_a, Fa<double, 2> ice_conv_mmr_a, Fa<double, 2> liq_dim_a, Fa<double, 2> ice_dim_a, Fa<double, 2> liq_conv_dim_a, Fa<double, 2> ice_conv_dim_a, Fa<double, 2> liq_rsd_a, Fa<double, 2> ice_rsd_a, Fa<double, 2> liq_conv_rsd_a, Fa<double, 2> ice_conv_rsd_a, Fa<double, 2> liq_nc_a, Fa<double, 2> ice_nc_a, Fa<double, 2> liq_conv_nc_a, Fa<double, 2> ice_conv_nc_a, Fa<double, 1> cloud_frac_1d_a, Fa<double, 1> conv_frac_1d_a, Fa<double, 1> liq_frac_1d_a, Fa<double, 1> ice_frac_1d_a, Fa<double, 1> liq_conv_frac_1d_a, Fa<double, 1> ice_conv_frac_1d_a, Fa<double, 1> liq_mmr_1d_a, Fa<double, 1> ice_mmr_1d_a, Fa<double, 1> liq_conv_mmr_1d_a, Fa<double, 1> ice_conv_mmr_1d_a, Fa<double, 1> liq_dim_1d_a, Fa<double, 1> ice_dim_1d_a, Fa<double, 1> liq_conv_dim_1d_a, Fa<double, 1> ice_conv_dim_1d_a, Fa<double, 1> liq_rsd_1d_a, Fa<double, 1> ice_rsd_1d_a, Fa<double, 1> liq_conv_rsd_1d_a, Fa<double, 1> ice_conv_rsd_1d_a, Fa<double, 1> liq_nc_1d_a, Fa<double, 1> ice_nc_1d_a, Fa<double, 1> liq_conv_nc_1d_a, Fa<double, 1> ice_conv_nc_1d_a, double* liq_dim_constant_p, double* liq_conv_dim_constant_p, double* cloud_vertical_decorr_p, double* conv_vertical_decorr_p, double* cloud_horizontal_rsd_p, double* liq_dim_aparam_p, double* liq_dim_bparam_p, Fa<double, 2> layer_heat_capacity_a, Fa<double, 1> layer_heat_capacity_1d_a, int* i_source_p, int* i_scatter_method_p, int* i_gas_overlap_p, int* i_cloud_representation_p, int* i_overlap_p, int* i_inhom_p, int* i_cloud_entrapment_p, int* i_mcica_sampling_p, int* i_st_water_p, int* i_cnv_water_p, int* i_st_ice_p, int* i_cnv_ice_p, int* i_drop_re_p, Fa<int, 1> rand_seed_a, lg* l_rayleigh_p, lg* l_mixing_ratio_p, lg* l_aerosol_mode_p, Fa<double, 3> aer_mix_ratio_a, Fa<double, 4> aer_absorption_a, Fa<double, 4> aer_scattering_a, Fa<double, 4> aer_asymmetry_a, Fa<double, 1> aer_mix_ratio_1d_a, Fa<double, 1> aer_absorption_1d_a, Fa<double, 1> aer_scattering_1d_a, Fa<double, 1> aer_asymmetry_1d_a, Fa<double, 2> mean_rel_humidity_a, Fa<double, 1> mean_rel_humidity_1d_a, lg* l_water_soluble_p, Fa<double, 2> water_soluble_a, Fa<double, 1> water_soluble_1d_a, lg* l_dust_like_p, Fa<double, 2> dust_like_a, Fa<double, 1> dust_like_1d_a, lg* l_oceanic_p, Fa<double, 2> oceanic_a, Fa<double, 1> oceanic_1d_a, lg* l_soot_p, Fa<double, 2> soot_a, Fa<double, 1> soot_1d_a, lg* l_ash_p, Fa<double, 2> ash_a, Fa<double, 1> ash_1d_a, lg* l_sulphuric_p, Fa<double, 2> sulphuric_a, Fa<double, 1> sulphuric_1d_a, lg* l_ammonium_sulphate_p, Fa<double, 2> ammonium_sulphate_a, Fa<double, 1> ammonium_sulphate_1d_a, lg* l_saharan_dust_p, Fa<double, 2> saharan_dust_a, Fa<double, 1> saharan_dust_1d_a, lg* l_accum_sulphate_p, Fa<double, 2> accum_sulphate_a, Fa<double, 1> accum_sulphate_1d_a, lg* l_aitken_sulphate_p, Fa<double, 2> aitken_sulphate_a, Fa<double, 1> aitken_sulphate_1d_a, lg* l_fresh_soot_p, Fa<double, 2> fresh_soot_a, Fa<double, 1> fresh_soot_1d_a, lg* l_aged_soot_p, Fa<double, 2> aged_soot_a, Fa<double, 1> aged_soot_1d_a, lg* l_sodium_chloride_p, Fa<double, 2> sodium_chloride_a, Fa<double, 1> sodium_chloride_1d_a, lg* l_seasalt_film_p, Fa<double, 2> seasalt_film_a, Fa<double, 1> seasalt_film_1d_a, lg* l_seasalt_jet_p, Fa<double, 2> seasalt_jet_a, Fa<double, 1> seasalt_jet_1d_a, lg* l_dust_div1_p, Fa<double, 2> dust_div1_a, Fa<double, 1> dust_div1_1d_a, lg* l_dust_div2_p, Fa<double, 2> dust_div2_a, Fa<double, 1> dust_div2_1d_a, lg* l_dust_div3_p, Fa<double, 2> dust_div3_a, Fa<double, 1> dust_div3_1d_a, lg* l_dust_div4_p, Fa<double, 2> dust_div4_a, Fa<double, 1> dust_div4_1d_a, lg* l_dust_div5_p, Fa<double, 2> dust_div5_a, Fa<double, 1> dust_div5_1d_a, lg* l_dust_div6_p, Fa<double, 2> dust_div6_a, Fa<double, 1> dust_div6_1d_a, lg* l_biomass_1_p, Fa<double, 2> biomass_1_a, Fa<double, 1> biomass_1_1d_a, lg* l_biomass_2_p, Fa<double, 2> biomass_2_a, Fa<double, 1> biomass_2_1d_a, lg* l_biogenic_p, Fa<double, 2> biogenic_a, Fa<double, 1> biogenic_1d_a, lg* l_ocff_fresh_p, Fa<double, 2> ocff_fresh_a, Fa<double, 1> ocff_fresh_1d_a, lg* l_ocff_aged_p, Fa<double, 2> ocff_aged_a, Fa<double, 1> ocff_aged_1d_a, lg* l_delta_p, Fa<double, 2> delta_a, Fa<double, 1> delta_1d_a, lg* l_murk_p, Fa<double, 2> murk_a, Fa<double, 1> murk_1d_a, lg* l_nitrate_p, Fa<double, 2> nitrate_a, Fa<double, 1> nitrate_1d_a, lg* l_twobindust_1_p, Fa<double, 2> twobindust_1_a, Fa<double, 1> twobindust_1_1d_a, lg* l_twobindust_2_p, Fa<double, 2> twobindust_2_a, Fa<double, 1> twobindust_2_1d_a, lg* l_invert_p, lg* l_profile_last_p, lg* l_debug_p, int* i_profile_debug_p) {
  using socrates_set_spectrum::spectrum_array_name;
  using socrates_set_spectrum::spectrum_array;
  using socrates_set_spectrum::mcica_spectrum_name;
  using socrates_set_spectrum::mcica_data_array;
  using errormessagelength_mod::errormessagelength;
  using rad_pcf::i_normal;
  using rad_pcf::i_err_fatal;
  const auto& ip_cloud_representation_off = rad_pcf::ip_cloud_off;
  const auto& ip_inhom_mcica = rad_pcf::ip_mcica;
  Fa<int, 1> profile_list = profile_list_a.rebase(1);
  Fa<double, 2> p_layer = p_layer_a.rebase(1, 1);
  Fa<double, 2> t_layer = t_layer_a.rebase(1, 1);
  Fa<double, 2> p_level = p_level_a.rebase(1, 1);
  Fa<double, 2> t_level = t_level_a.rebase(1, 1);
  Fa<double, 2> r_layer = r_layer_a.rebase(1, 1);
  Fa<double, 2> r_level = r_level_a.rebase(1, 1);
  Fa<double, 2> mass = mass_a.rebase(1, 1);
  Fa<double, 2> density = density_a.rebase(1, 1);
  Fa<double, 2> h2o = h2o_a.rebase(1, 1);
  Fa<double, 2> co2 = co2_a.rebase(1, 1);
  Fa<double, 2> o3 = o3_a.rebase(1, 1);
  Fa<double, 2> n2o = n2o_a.rebase(1, 1);
  Fa<double, 2> co = co_a.rebase(1, 1);
  Fa<double, 2> ch4 = ch4_a.rebase(1, 1);
  Fa<double, 2> o2 = o2_a.rebase(1, 1);
  Fa<double, 2> no = no_a.rebase(1, 1);
  Fa<double, 2> so2 = so2_a.rebase(1, 1);
  Fa<double, 2> no2 = no2_a.rebase(1, 1);
  Fa<double, 2> nh3 = nh3_a.rebase(1, 1);
  Fa<double, 2> hno3 = hno3_a.rebase(1, 1);
  Fa<double, 2> n2 = n2_a.rebase(1, 1);
  Fa<double, 2> cfc11 = cfc11_a.rebase(1, 1);
  Fa<double, 2> cfc12 = cfc12_a.rebase(1, 1);
  Fa<double, 2> cfc113 = cfc113_a.rebase(1, 1);
  Fa<double, 2> hcfc22 = hcfc22_a.rebase(1, 1);
  Fa<double, 2> hfc125 = hfc125_a.rebase(1, 1);
  Fa<double, 2> hfc134a = hfc134a_a.rebase(1, 1);
  Fa<double, 2> cfc114 = cfc114_a.rebase(1, 1);
  Fa<double, 2> tio = tio_a.rebase(1, 1);
  Fa<double, 2> vo = vo_a.rebase(1, 1);
  Fa<double, 2> h2 = h2_a.rebase(1, 1);
  Fa<double, 2> he = he_a.rebase(1, 1);
  Fa<double, 2> ocs = ocs_a.rebase(1, 1);
  Fa<double, 2> na = na_a.rebase(1, 1);
  Fa<double, 2> k = k_a.rebase(1, 1);
  Fa<double, 2> feh = feh_a.rebase(1, 1);
  Fa<double, 2> crh = crh_a.rebase(1, 1);
  Fa<double, 2> li = li_a.rebase(1, 1);
  Fa<double, 2> rb = rb_a.rebase(1, 1);
  Fa<double, 2> cs = cs_a.rebase(1, 1);
  Fa<double, 2> ph3 = ph3_a.rebase(1, 1);
  Fa<double, 2> c2h2 = c2h2_a.rebase(1, 1);
  Fa<double, 2> hcn = hcn_a.rebase(1, 1);
  Fa<double, 2> h2s = h2s_a.rebase(1, 1);
  Fa<double, 2> ar = ar_a.rebase(1, 1);
  Fa<double, 2> o = o_a.rebase(1, 1);
  Fa<double, 2> n = n_a.rebase(1, 1);
  Fa<double, 2> no3 = no3_a.rebase(1, 1);
  Fa<double, 2> n2o5 = n2o5_a.rebase(1, 1);
  Fa<double, 2> hono = hono_a.rebase(1, 1);
  Fa<double, 2> ho2no2 = ho2no2_a.rebase(1, 1);
  Fa<double, 2> h2o2 = h2o2_a.rebase(1, 1);
  Fa<double, 2> c2h6 = c2h6_a.rebase(1, 1);
  Fa<double, 2> ch3 = ch3_a.rebase(1, 1);
  Fa<double, 2> h2co = h2co_a.rebase(1, 1);
  Fa<double, 2> ho2 = ho2_a.rebase(1, 1);
  Fa<double, 2> hdo = hdo_a.rebase(1, 1);
  Fa<double, 2> hcl = hcl_a.rebase(1, 1);
  Fa<double, 2> hf = hf_a.rebase(1, 1);
  Fa<double, 2> cosso = cosso_a.rebase(1, 1);
  Fa<double, 2> tosso = tosso_a.rebase(1, 1);
  Fa<double, 2> yosos = yosos_a.rebase(1, 1);
  Fa<double, 2> ch3cho = ch3cho_a.rebase(1, 1);
  Fa<double, 2> ch3ooh = ch3ooh_a.rebase(1, 1);
  Fa<double, 2> ch3coch3 = ch3coch3_a.rebase(1, 1);
  Fa<double, 2> ch3cocho = ch3cocho_a.rebase(1, 1);
  Fa<double, 2> chocho = chocho_a.rebase(1, 1);
  Fa<double, 2> c2h5cho = c2h5cho_a.rebase(1, 1);
  Fa<double, 2> hoch2cho = hoch2cho_a.rebase(1, 1);
  Fa<double, 2> c2h5coch3 = c2h5coch3_a.rebase(1, 1);
  Fa<double, 2> mvk = mvk_a.rebase(1, 1);
  Fa<double, 2> macr = macr_a.rebase(1, 1);
  Fa<double, 2> pan = pan_a.rebase(1, 1);
  Fa<double, 2> ch3ono2 = ch3ono2_a.rebase(1, 1);
  Fa<double, 1> p_layer_1d = p_layer_1d_a.rebase(1);
  Fa<double, 1> t_layer_1d = t_layer_1d_a.rebase(1);
  Fa<double, 1> p_level_1d = p_level_1d_a.rebase(1);
  Fa<double, 1> t_level_1d = t_level_1d_a.rebase(1);
  Fa<double, 1> r_layer_1d = r_layer_1d_a.rebase(1);
  Fa<double, 1> r_level_1d = r_level_1d_a.rebase(1);
  Fa<double, 1> mass_1d = mass_1d_a.rebase(1);
  Fa<double, 1> density_1d = density_1d_a.rebase(1);
  Fa<double, 1> h2o_1d = h2o_1d_a.rebase(1);
  Fa<double, 1> co2_1d = co2_1d_a.rebase(1);
  Fa<double, 1> o3_1d = o3_1d_a.rebase(1);
  Fa<double, 1> n2o_1d = n2o_1d_a.rebase(1);
  Fa<double, 1> co_1d = co_1d_a.rebase(1);
  Fa<double, 1> ch4_1d = ch4_1d_a.rebase(1);
  Fa<double, 1> o2_1d = o2_1d_a.rebase(1);
  Fa<double, 1> no_1d = no_1d_a.rebase(1);
  Fa<double, 1> so2_1d = so2_1d_a.rebase(1);
  Fa<double, 1> no2_1d = no2_1d_a.rebase(1);
  Fa<double, 1> nh3_1d = nh3_1d_a.rebase(1);
  Fa<double, 1> hno3_1d = hno3_1d_a.rebase(1);
  Fa<double, 1> n2_1d = n2_1d_a.rebase(1);
  Fa<double, 1> cfc11_1d = cfc11_1d_a.rebase(1);
  Fa<double, 1> cfc12_1d = cfc12_1d_a.rebase(1);
  Fa<double, 1> cfc113_1d = cfc113_1d_a.rebase(1);
  Fa<double, 1> hcfc22_1d = hcfc22_1d_a.rebase(1);
  Fa<double, 1> hfc125_1d = hfc125_1d_a.rebase(1);
  Fa<double, 1> hfc134a_1d = hfc134a_1d_a.rebase(1);
  Fa<double, 1> cfc114_1d = cfc114_1d_a.rebase(1);
  Fa<double, 1> tio_1d = tio_1d_a.rebase(1);
  Fa<double, 1> vo_1d = vo_1d_a.rebase(1);
  Fa<double, 1> h2_1d = h2_1d_a.rebase(1);
  Fa<double, 1> he_1d = he_1d_a.rebase(1);
  Fa<double, 1> ocs_1d = ocs_1d_a.rebase(1);
  Fa<double, 1> na_1d = na_1d_a.rebase(1);
  Fa<double, 1> k_1d = k_1d_a.rebase(1);
  Fa<double, 1> feh_1d = feh_1d_a.rebase(1);
  Fa<double, 1> crh_1d = crh_1d_a.rebase(1);
  Fa<double, 1> li_1d = li_1d_a.rebase(1);
  Fa<double, 1> rb_1d = rb_1d_a.rebase(1);
  Fa<double, 1> cs_1d = cs_1d_a.rebase(1);
  Fa<double, 1> ph3_1d = ph3_1d_a.rebase(1);
  Fa<double, 1> c2h2_1d = c2h2_1d_a.rebase(1);
  Fa<double, 1> hcn_1d = hcn_1d_a.rebase(1);
  Fa<double, 1> h2s_1d = h2s_1d_a.rebase(1);
  Fa<double, 1> ar_1d = ar_1d_a.rebase(1);
  Fa<double, 1> o_1d = o_1d_a.rebase(1);
  Fa<double, 1> n_1d = n_1d_a.rebase(1);
  Fa<double, 1> no3_1d = no3_1d_a.rebase(1);
  Fa<double, 1> n2o5_1d = n2o5_1d_a.rebase(1);
  Fa<double, 1> hono_1d = hono_1d_a.rebase(1);
  Fa<double, 1> ho2no2_1d = ho2no2_1d_a.rebase(1);
  Fa<double, 1> h2o2_1d = h2o2_1d_a.rebase(1);
  Fa<double, 1> c2h6_1d = c2h6_1d_a.rebase(1);
  Fa<double, 1> ch3_1d = ch3_1d_a.rebase(1);
  Fa<double, 1> h2co_1d = h2co_1d_a.rebase(1);
  Fa<double, 1> ho2_1d = ho2_1d_a.rebase(1);
  Fa<double, 1> hdo_1d = hdo_1d_a.rebase(1);
  Fa<double, 1> hcl_1d = hcl_1d_a.rebase(1);
  Fa<double, 1> hf_1d = hf_1d_a.rebase(1);
  Fa<double, 1> cosso_1d = cosso_1d_a.rebase(1);
  Fa<double, 1> tosso_1d = tosso_1d_a.rebase(1);
  Fa<double, 1> yosos_1d = yosos_1d_a.rebase(1);
  Fa<double, 1> ch3cho_1d = ch3cho_1d_a.rebase(1);
  Fa<double, 1> ch3ooh_1d = ch3ooh_1d_a.rebase(1);
  Fa<double, 1> ch3coch3_1d = ch3coch3_1d_a.rebase(1);
  Fa<double, 1> ch3cocho_1d = ch3cocho_1d_a.rebase(1);
  Fa<double, 1> chocho_1d = chocho_1d_a.rebase(1);
  Fa<double, 1> c2h5cho_1d = c2h5cho_1d_a.rebase(1);
  Fa<double, 1> hoch2cho_1d = hoch2cho_1d_a.rebase(1);
  Fa<double, 1> c2h5coch3_1d = c2h5coch3_1d_a.rebase(1);
  Fa<double, 1> mvk_1d = mvk_1d_a.rebase(1);
  Fa<double, 1> macr_1d = macr_1d_a.rebase(1);
  Fa<double, 1> pan_1d = pan_1d_a.rebase(1);
  Fa<double, 1> ch3ono2_1d = ch3ono2_1d_a.rebase(1);
  Fa<double, 1> t_ground = t_ground_a.rebase(1);
  Fa<double, 2> flux_ground = flux_ground_a.rebase(1, 1);
  Fa<double, 1> flux_ground_1d = flux_ground_1d_a.rebase(1);
  Fa<double, 1> cos_zenith_angle = cos_zenith_angle_a.rebase(1);
  Fa<double, 1> solar_irrad = solar_irrad_a.rebase(1);
  Fa<double, 1> orog_corr = orog_corr_a.rebase(1);
  Fa<double, 2> albedo_diff = albedo_diff_a.rebase(1, 1);
  Fa<double, 2> albedo_dir = albedo_dir_a.rebase(1, 1);
  Fa<double, 1> albedo_diff_1d = albedo_diff_1d_a.rebase(1);
  Fa<double, 1> albedo_dir_1d = albedo_dir_1d_a.rebase(1);
  Fa<lg, 1> l_flux_tile = l_flux_tile_a.rebase(1);
  Fa<double, 2> frac_tile = frac_tile_a.rebase(1, 1);
  Fa<double, 2> t_tile = t_tile_a.rebase(1, 1);
  Fa<double, 3> flux_tile = flux_tile_a.rebase(1, 1, 1);
  Fa<double, 3> albedo_diff_tile = albedo_diff_tile_a.rebase(1, 1, 1);
  Fa<double, 3> albedo_dir_tile = albedo_dir_tile_a.rebase(1, 1, 1);
  Fa<double, 1> frac_tile_1d = frac_tile_1d_a.rebase(1);
  Fa<double, 1> t_tile_1d = t_tile_1d_a.rebase(1);
  Fa<double, 1> flux_tile_1d = flux_tile_1d_a.rebase(1);
  Fa<double, 1> albedo_diff_tile_1d = albedo_diff_tile_1d_a.rebase(1);
  Fa<double, 1> albedo_dir_tile_1d = albedo_dir_tile_1d_a.rebase(1);
  Fa<double, 2> cloud_frac = cloud_frac_a.rebase(1, 1);
  Fa<double, 2> conv_frac = conv_frac_a.rebase(1, 1);
  Fa<double, 2> liq_frac = liq_frac_a.rebase(1, 1);
  Fa<double, 2> ice_frac = ice_frac_a.rebase(1, 1);
  Fa<double, 2> liq_conv_frac = liq_conv_frac_a.rebase(1, 1);
  Fa<double, 2> ice_conv_frac = ice_conv_frac_a.rebase(1, 1);
  Fa<double, 2> liq_mmr = liq_mmr_a.rebase(1, 1);
  Fa<double, 2> ice_mmr = ice_mmr_a.rebase(1, 1);
  Fa<double, 2> liq_conv_mmr = liq_conv_mmr_a.rebase(1, 1);
  Fa<double, 2> ice_conv_mmr = ice_conv_mmr_a.rebase(1, 1);
  Fa<double, 2> liq_dim = liq_dim_a.rebase(1, 1);
  Fa<double, 2> ice_dim = ice_dim_a.rebase(1, 1);
  Fa<double, 2> liq_conv_dim = liq_conv_dim_a.rebase(1, 1);
  Fa<double, 2> ice_conv_dim = ice_conv_dim_a.rebase(1, 1);
  Fa<double, 2> liq_rsd = liq_rsd_a.rebase(1, 1);
  Fa<double, 2> ice_rsd = ice_rsd_a.rebase(1, 1);
  Fa<double, 2> liq_conv_rsd = liq_conv_rsd_a.rebase(1, 1);
  Fa<double, 2> ice_conv_rsd = ice_conv_rsd_a.rebase(1, 1);
  Fa<double, 2> liq_nc = liq_nc_a.rebase(1, 1);
  Fa<double, 2> ice_nc = ice_nc_a.rebase(1, 1);
  Fa<double, 2> liq_conv_nc = liq_conv_nc_a.rebase(1, 1);
  Fa<double, 2> ice_conv_nc = ice_conv_nc_a.rebase(1, 1);
  Fa<double, 1> cloud_frac_1d = cloud_frac_1d_a.rebase(1);
  Fa<double, 1> conv_frac_1d = conv_frac_1d_a.rebase(1);
  Fa<double, 1> liq_frac_1d = liq_frac_1d_a.rebase(1);
  Fa<double, 1> ice_frac_1d = ice_frac_1d_a.rebase(1);
  Fa<double, 1> liq_conv_frac_1d = liq_conv_frac_1d_a.rebase(1);
  Fa<double, 1> ice_conv_frac_1d = ice_conv_frac_1d_a.rebase(1);
  Fa<double, 1> liq_mmr_1d = liq_mmr_1d_a.rebase(1);
  Fa<double, 1> ice_mmr_1d = ice_mmr_1d_a.rebase(1);
  Fa<double, 1> liq_conv_mmr_1d = liq_conv_mmr_1d_a.rebase(1);
  Fa<double, 1> ice_conv_mmr_1d = ice_conv_mmr_1d_a.rebase(1);
  Fa<double, 1> liq_dim_1d = liq_dim_1d_a.rebase(1);
  Fa<double, 1> ice_dim_1d = ice_dim_1d_a.rebase(1);
  Fa<double, 1> liq_conv_dim_1d = liq_conv_dim_1d_a.rebase(1);
  Fa<double, 1> ice_conv_dim_1d = ice_conv_dim_1d_a.rebase(1);
  Fa<double, 1> liq_rsd_1d = liq_rsd_1d_a.rebase(1);
  Fa<double, 1> ice_rsd_1d = ice_rsd_1d_a.rebase(1);
  Fa<double, 1> liq_conv_rsd_1d = liq_conv_rsd_1d_a.rebase(1);
  Fa<double, 1> ice_conv_rsd_1d = ice_conv_rsd_1d_a.rebase(1);
  Fa<double, 1> liq_nc_1d = liq_nc_1d_a.rebase(1);
  Fa<double, 1> ice_nc_1d = ice_nc_1d_a.rebase(1);
  Fa<double, 1> liq_conv_nc_1d = liq_conv_nc_1d_a.rebase(1);
  Fa<double, 1> ice_conv_nc_1d = ice_conv_nc_1d_a.rebase(1);
  Fa<double, 2> layer_heat_capacity = layer_heat_capacity_a.rebase(1, 1);
  Fa<double, 1> layer_heat_capacity_1d = layer_heat_capacity_1d_a.rebase(1);
  Fa<int, 1> rand_seed = rand_seed_a.rebase(1);
  Fa<double, 3> aer_mix_ratio = aer_mix_ratio_a.rebase(1, 1, 1);
  Fa<double, 4> aer_absorption = aer_absorption_a.rebase(1, 1, 1, 1);
  Fa<double, 4> aer_scattering = aer_scattering_a.rebase(1, 1, 1, 1);
  Fa<double, 4> aer_asymmetry = aer_asymmetry_a.rebase(1, 1, 1, 1);
  Fa<double, 1> aer_mix_ratio_1d = aer_mix_ratio_1d_a.rebase(1);
  Fa<double, 1> aer_absorption_1d = aer_absorption_1d_a.rebase(1);
  Fa<double, 1> aer_scattering_1d = aer_scattering_1d_a.rebase(1);
  Fa<double, 1> aer_asymmetry_1d = aer_asymmetry_1d_a.rebase(1);
  Fa<double, 2> mean_rel_humidity = mean_rel_humidity_a.rebase(1, 1);
  Fa<double, 1> mean_rel_humidity_1d = mean_rel_humidity_1d_a.rebase(1);
  Fa<double, 2> water_soluble = water_soluble_a.rebase(1, 1);
  Fa<double, 1> water_soluble_1d = water_soluble_1d_a.rebase(1);
  Fa<double, 2> dust_like = dust_like_a.rebase(1, 1);
  Fa<double, 1> dust_like_1d = dust_like_1d_a.rebase(1);
  Fa<double, 2> oceanic = oceanic_a.rebase(1, 1);
  Fa<double, 1> oceanic_1d = oceanic_1d_a.rebase(1);
  Fa<double, 2> soot = soot_a.rebase(1, 1);
  Fa<double, 1> soot_1d = soot_1d_a.rebase(1);
  Fa<double, 2> ash = ash_a.rebase(1, 1);
  Fa<double, 1> ash_1d = ash_1d_a.rebase(1);
  Fa<double, 2> sulphuric = sulphuric_a.rebase(1, 1);
  Fa<double, 1> sulphuric_1d = sulphuric_1d_a.rebase(1);
  Fa<double, 2> ammonium_sulphate = ammonium_sulphate_a.rebase(1, 1);
  Fa<double, 1> ammonium_sulphate_1d = ammonium_sulphate_1d_a.rebase(1);
  Fa<double, 2> saharan_dust = saharan_dust_a.rebase(1, 1);
  Fa<double, 1> saharan_dust_1d = saharan_dust_1d_a.rebase(1);
  Fa<double, 2> accum_sulphate = accum_sulphate_a.rebase(1, 1);
  Fa<double, 1> accum_sulphate_1d = accum_sulphate_1d_a.rebase(1);
  Fa<double, 2> aitken_sulphate = aitken_sulphate_a.rebase(1, 1);
  Fa<double, 1> aitken_sulphate_1d = aitken_sulphate_1d_a.rebase(1);
  Fa<double, 2> fresh_soot = fresh_soot_a.rebase(1, 1);
  Fa<double, 1> fresh_soot_1d = fresh_soot_1d_a.rebase(1);
  Fa<double, 2> aged_soot = aged_soot_a.rebase(1, 1);
  Fa<double, 1> aged_soot_1d = aged_soot_1d_a.rebase(1);
  Fa<double, 2> sodium_chloride = sodium_chloride_a.rebase(1, 1);
  Fa<double, 1> sodium_chloride_1d = sodium_chloride_1d_a.rebase(1);
  Fa<double, 2> seasalt_film = seasalt_film_a.rebase(1, 1);
  Fa<double, 1> seasalt_film_1d = seasalt_film_1d_a.rebase(1);
  Fa<double, 2> seasalt_jet = seasalt_jet_a.rebase(1, 1);
  Fa<double, 1> seasalt_jet_1d = seasalt_jet_1d_a.rebase(1);
  Fa<double, 2> dust_div1 = dust_div1_a.rebase(1, 1);
  Fa<double, 1> dust_div1_1d = dust_div1_1d_a.rebase(1);
  Fa<double, 2> dust_div2 = dust_div2_a.rebase(1, 1);
  Fa<double, 1> dust_div2_1d = dust_div2_1d_a.rebase(1);
  Fa<double, 2> dust_div3 = dust_div3_a.rebase(1, 1);
  Fa<double, 1> dust_div3_1d = dust_div3_1d_a.rebase(1);
  Fa<double, 2> dust_div4 = dust_div4_a.rebase(1, 1);
  Fa<double, 1> dust_div4_1d = dust_div4_1d_a.rebase(1);
  Fa<double, 2> dust_div5 = dust_div5_a.rebase(1, 1);
  Fa<double, 1> dust_div5_1d = dust_div5_1d_a.rebase(1);
  Fa<double, 2> dust_div6 = dust_div6_a.rebase(1, 1);
  Fa<double, 1> dust_div6_1d = dust_div6_1d_a.rebase(1);
  Fa<double, 2> biomass_1 = biomass_1_a.rebase(1, 1);
  Fa<double, 1> biomass_1_1d = biomass_1_1d_a.rebase(1);
  Fa<double, 2> biomass_2 = biomass_2_a.rebase(1, 1);
  Fa<double, 1> biomass_2_1d = biomass_2_1d_a.rebase(1);
  Fa<double, 2> biogenic = biogenic_a.rebase(1, 1);
  Fa<double, 1> biogenic_1d = biogenic_1d_a.rebase(1);
  Fa<double, 2> ocff_fresh = ocff_fresh_a.rebase(1, 1);
  Fa<double, 1> ocff_fresh_1d = ocff_fresh_1d_a.rebase(1);
  Fa<double, 2> ocff_aged = ocff_aged_a.rebase(1, 1);
  Fa<double, 1> ocff_aged_1d = ocff_aged_1d_a.rebase(1);
  Fa<double, 2> delta = delta_a.rebase(1, 1);
  Fa<double, 1> delta_1d = delta_1d_a.rebase(1);
  Fa<double, 2> murk = murk_a.rebase(1, 1);
  Fa<double, 1> murk_1d = murk_1d_a.rebase(1);
  Fa<double, 2> nitrate = nitrate_a.rebase(1, 1);
  Fa<double, 1> nitrate_1d = nitrate_1d_a.rebase(1);
  Fa<double, 2> twobindust_1 = twobindust_1_a.rebase(1, 1);
  Fa<double, 1> twobindust_1_1d = twobindust_1_1d_a.rebase(1);
  Fa<double, 2> twobindust_2 = twobindust_2_a.rebase(1, 1);
  Fa<double, 1> twobindust_2_1d = twobindust_2_1d_a.rebase(1);
  const std::string routinename = "RUNES";
  strspecdata* spec = nullptr;
  strmcica* mcica = nullptr;
  strmcica mcica_dummy;
  strctrl control;
  strdim dimen;
  stratm atm;
  strbound bound;
  strcld cld;
  straer aer;
  strout radout;
  strctrl control_clean;
  strout radout_clean;
  [[maybe_unused]] int id_spec = uninit_value<int>();
  [[maybe_unused]] int id_mcica = uninit_value<int>();
  static int ierr = i_normal;
  std::string cmessage(errormessagelength, ' ');
  spec = nullptr;
  mcica = nullptr;
  if ((spectrum_name_p != nullptr)) {
    { const int _e1 = fsize(spectrum_array);
    for (id_spec = 1; id_spec <= _e1; ++id_spec) {
      if ((fseq(spectrum_array_name(id_spec), (*spectrum_name_p)))) break;
      if ((id_spec == fsize(spectrum_array))) {
        cmessage = "Spectrum name not found.";
        ierr = i_err_fatal;
        throw std::runtime_error("runes: error exit (ereport): " + ftrim(cmessage));
      }
    } }
    spec = &spectrum_array(id_spec);
    mcica = &mcica_dummy;
    if (((i_cloud_representation_p != nullptr) && (i_inhom_p != nullptr))) {
      if (((((*i_cloud_representation_p) != ip_cloud_representation_off)) && (((*i_inhom_p) == ip_inhom_mcica)))) {
        if ((mcica_data_array.allocated() && mcica_spectrum_name.allocated())) {
          { const int _e2 = fsize(mcica_data_array);
          for (id_mcica = 1; id_mcica <= _e2; ++id_mcica) {
            if ((fseq(mcica_spectrum_name((*i_source_p), id_mcica), (*spectrum_name_p)))) break;
            if ((id_mcica == fsize(mcica_data_array))) {
              cmessage = "Spectrum name not associated with MCICA data.";
              ierr = i_err_fatal;
              throw std::runtime_error("runes: error exit (ereport): " + ftrim(cmessage));
            }
          } }
          mcica = &mcica_data_array(id_mcica);
        } else {
          cmessage = "MCICA data has not been read in correctly.";
          ierr = i_err_fatal;
          throw std::runtime_error("runes: error exit (ereport): " + ftrim(cmessage));
        }
      }
    }
  } else if ((spectrum_p != nullptr)) {
    spec = spectrum_p;
    mcica = &mcica_dummy;
    if (((i_cloud_representation_p != nullptr) && (i_inhom_p != nullptr))) {
      if (((((*i_cloud_representation_p) != ip_cloud_representation_off)) && (((*i_inhom_p) == ip_inhom_mcica)))) {
        if ((mcica_data_p != nullptr)) {
          mcica = mcica_data_p;
        } else {
          cmessage = "No mcica_data object has been passed to socrates_runes.";
          ierr = i_err_fatal;
          throw std::runtime_error("runes: error exit (ereport): " + ftrim(cmessage));
        }
      }
    }
  } else {
    cmessage = "No spectrum name or object supplied.";
    ierr = i_err_fatal;
    throw std::runtime_error("runes: error exit (ereport): " + ftrim(cmessage));
  }
  set_control(control, diag, &(*spec), tmpaddr(static_cast<lg>(true)), l_rayleigh_p, nullptr, nullptr, nullptr, l_orog_p, nullptr, nullptr, nullptr, l_mixing_ratio_p, nullptr, l_aerosol_mode_p, nullptr, l_tile_p, l_flux_ground_p, l_flux_tile, n_tile_p, n_cloud_layer_p, n_aer_mode_p, i_source_p, i_scatter_method_p, i_gas_overlap_p, i_cloud_representation_p, i_overlap_p, i_inhom_p, i_cloud_entrapment_p, i_mcica_sampling_p, i_st_water_p, i_cnv_water_p, i_st_ice_p, i_cnv_ice_p, i_drop_re_p);
  set_dimen(dimen, control, n_profile, n_layer, &(*mcica), nullptr, n_tile_p, n_cloud_layer_p, n_aer_mode_p, n_subcol_gen_p, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr);
  set_atm(atm, control, dimen, (*spec), n_profile, n_layer, profile_list, n_layer_stride_p, n_level_stride_p, p_layer, t_layer, mass, density, p_level, t_level, r_layer, r_level, p_layer_1d, t_layer_1d, mass_1d, density_1d, p_level_1d, t_level_1d, r_layer_1d, r_level_1d, h2o, co2, o3, n2o, co, ch4, o2, no, so2, no2, nh3, hno3, n2, cfc11, cfc12, cfc113, hcfc22, hfc125, hfc134a, cfc114, tio, vo, h2, he, ocs, na, k, feh, crh, li, rb, cs, ph3, c2h2, hcn, h2s, ar, o, n, no3, n2o5, hono, ho2no2, h2o2, c2h6, ch3, h2co, ho2, hdo, hcl, hf, cosso, tosso, yosos, ch3cho, ch3ooh, ch3coch3, ch3cocho, chocho, c2h5cho, hoch2cho, c2h5coch3, mvk, macr, pan, ch3ono2, h2o_1d, co2_1d, o3_1d, n2o_1d, co_1d, ch4_1d, o2_1d, no_1d, so2_1d, no2_1d, nh3_1d, hno3_1d, n2_1d, cfc11_1d, cfc12_1d, cfc113_1d, hcfc22_1d, hfc125_1d, hfc134a_1d, cfc114_1d, tio_1d, vo_1d, h2_1d, he_1d, ocs_1d, na_1d, k_1d, feh_1d, crh_1d, li_1d, rb_1d, cs_1d, ph3_1d, c2h2_1d, hcn_1d, h2s_1d, ar_1d, o_1d, n_1d, no3_1d, n2o5_1d, hono_1d, ho2no2_1d, h2o2_1d, c2h6_1d, ch3_1d, h2co_1d, ho2_1d, hdo_1d, hcl_1d, hf_1d, cosso_1d, tosso_1d, yosos_1d, ch3cho_1d, ch3ooh_1d, ch3coch3_1d, ch3cocho_1d, chocho_1d, c2h5cho_1d, hoch2cho_1d, c2h5coch3_1d, mvk_1d, macr_1d, pan_1d, ch3ono2_1d, h2o_mix_ratio_p, co2_mix_ratio_p, o3_mix_ratio_p, n2o_mix_ratio_p, co_mix_ratio_p, ch4_mix_ratio_p, o2_mix_ratio_p, no_mix_ratio_p, so2_mix_ratio_p, no2_mix_ratio_p, nh3_mix_ratio_p, hno3_mix_ratio_p, n2_mix_ratio_p, cfc11_mix_ratio_p, cfc12_mix_ratio_p, cfc113_mix_ratio_p, hcfc22_mix_ratio_p, hfc125_mix_ratio_p, hfc134a_mix_ratio_p, cfc114_mix_ratio_p, tio_mix_ratio_p, vo_mix_ratio_p, h2_mix_ratio_p, he_mix_ratio_p, ocs_mix_ratio_p, na_mix_ratio_p, k_mix_ratio_p, feh_mix_ratio_p, crh_mix_ratio_p, li_mix_ratio_p, rb_mix_ratio_p, cs_mix_ratio_p, ph3_mix_ratio_p, c2h2_mix_ratio_p, hcn_mix_ratio_p, h2s_mix_ratio_p, ar_mix_ratio_p, o_mix_ratio_p, n_mix_ratio_p, no3_mix_ratio_p, n2o5_mix_ratio_p, hono_mix_ratio_p, ho2no2_mix_ratio_p, h2o2_mix_ratio_p, c2h6_mix_ratio_p, ch3_mix_ratio_p, h2co_mix_ratio_p, ho2_mix_ratio_p, hdo_mix_ratio_p, hcl_mix_ratio_p, hf_mix_ratio_p, cosso_mix_ratio_p, tosso_mix_ratio_p, yosos_mix_ratio_p, ch3cho_mix_ratio_p, ch3ooh_mix_ratio_p, ch3coch3_mix_ratio_p, ch3cocho_mix_ratio_p, chocho_mix_ratio_p, c2h5cho_mix_ratio_p, hoch2cho_mix_ratio_p, c2h5coch3_mix_ratio_p, mvk_mix_ratio_p, macr_mix_ratio_p, pan_mix_ratio_p, ch3ono2_mix_ratio_p, l_h2o_well_mixed_p, l_co2_well_mixed_p, l_o3_well_mixed_p, l_n2o_well_mixed_p, l_co_well_mixed_p, l_ch4_well_mixed_p, l_o2_well_mixed_p, l_no_well_mixed_p, l_so2_well_mixed_p, l_no2_well_mixed_p, l_nh3_well_mixed_p, l_hno3_well_mixed_p, l_n2_well_mixed_p, l_cfc11_well_mixed_p, l_cfc12_well_mixed_p, l_cfc113_well_mixed_p, l_hcfc22_well_mixed_p, l_hfc125_well_mixed_p, l_hfc134a_well_mixed_p, l_cfc114_well_mixed_p, l_tio_well_mixed_p, l_vo_well_mixed_p, l_h2_well_mixed_p, l_he_well_mixed_p, l_ocs_well_mixed_p, l_na_well_mixed_p, l_k_well_mixed_p, l_feh_well_mixed_p, l_crh_well_mixed_p, l_li_well_mixed_p, l_rb_well_mixed_p, l_cs_well_mixed_p, l_ph3_well_mixed_p, l_c2h2_well_mixed_p, l_hcn_well_mixed_p, l_h2s_well_mixed_p, l_ar_well_mixed_p, l_o_well_mixed_p, l_n_well_mixed_p, l_no3_well_mixed_p, l_n2o5_well_mixed_p, l_hono_well_mixed_p, l_ho2no2_well_mixed_p, l_h2o2_well_mixed_p, l_c2h6_well_mixed_p, l_ch3_well_mixed_p, l_h2co_well_mixed_p, l_ho2_well_mixed_p, l_hdo_well_mixed_p, l_hcl_well_mixed_p, l_hf_well_mixed_p, l_cosso_well_mixed_p, l_tosso_well_mixed_p, l_yosos_well_mixed_p, l_ch3cho_well_mixed_p, l_ch3ooh_well_mixed_p, l_ch3coch3_well_mixed_p, l_ch3cocho_well_mixed_p, l_chocho_well_mixed_p, l_c2h5cho_well_mixed_p, l_hoch2cho_well_mixed_p, l_c2h5coch3_well_mixed_p, l_mvk_well_mixed_p, l_macr_well_mixed_p, l_pan_well_mixed_p, l_ch3ono2_well_mixed_p, l_invert_p, l_profile_last_p, l_debug_p, i_profile_debug_p);
  set_bound(bound, control, dimen, (*spec), n_profile, profile_list, n_tile_p, t_ground, flux_ground, flux_ground_1d, cos_zenith_angle, solar_irrad, orog_corr, l_grey_albedo_p, grey_albedo_p, albedo_diff, albedo_dir, albedo_diff_1d, albedo_dir_1d, frac_tile, t_tile, flux_tile, albedo_diff_tile, albedo_dir_tile, frac_tile_1d, t_tile_1d, flux_tile_1d, albedo_diff_tile_1d, albedo_dir_tile_1d, l_profile_last_p, l_debug_p, i_profile_debug_p);
  set_cld(cld, control, dimen, (*spec), atm, profile_list, n_layer_stride_p, cloud_frac, conv_frac, liq_frac, ice_frac, liq_conv_frac, ice_conv_frac, liq_mmr, ice_mmr, liq_conv_mmr, ice_conv_mmr, liq_rsd, ice_rsd, liq_conv_rsd, ice_conv_rsd, cloud_frac_1d, conv_frac_1d, liq_frac_1d, ice_frac_1d, liq_conv_frac_1d, ice_conv_frac_1d, liq_mmr_1d, ice_mmr_1d, liq_conv_mmr_1d, ice_conv_mmr_1d, liq_rsd_1d, ice_rsd_1d, liq_conv_rsd_1d, ice_conv_rsd_1d, cloud_vertical_decorr_p, conv_vertical_decorr_p, cloud_horizontal_rsd_p, l_invert_p, l_profile_last_p, l_debug_p, i_profile_debug_p);
  set_cld_dim(cld, control, dimen, (*spec), atm, profile_list, n_layer_stride_p, liq_nc, ice_nc, liq_conv_nc, ice_conv_nc, liq_dim, ice_dim, liq_conv_dim, ice_conv_dim, liq_nc_1d, ice_nc_1d, liq_conv_nc_1d, ice_conv_nc_1d, liq_dim_1d, ice_dim_1d, liq_conv_dim_1d, ice_conv_dim_1d, liq_dim_constant_p, liq_conv_dim_constant_p, liq_dim_aparam_p, liq_dim_bparam_p, l_invert_p, l_profile_last_p, l_debug_p, i_profile_debug_p);
  set_cld_mcica(cld, (*mcica), control, dimen, (*spec), atm, profile_list, rand_seed);
  set_aer(aer, control, dimen, (*spec), n_profile, n_layer, n_aer_mode_p, profile_list, n_layer_stride_p, n_aer_layer_p, aer_mix_ratio, aer_absorption, aer_scattering, aer_asymmetry, aer_mix_ratio_1d, aer_absorption_1d, aer_scattering_1d, aer_asymmetry_1d, mean_rel_humidity, mean_rel_humidity_1d, l_water_soluble_p, water_soluble, water_soluble_1d, l_dust_like_p, dust_like, dust_like_1d, l_oceanic_p, oceanic, oceanic_1d, l_soot_p, soot, soot_1d, l_ash_p, ash, ash_1d, l_sulphuric_p, sulphuric, sulphuric_1d, l_ammonium_sulphate_p, ammonium_sulphate, ammonium_sulphate_1d, l_saharan_dust_p, saharan_dust, saharan_dust_1d, l_accum_sulphate_p, accum_sulphate, accum_sulphate_1d, l_aitken_sulphate_p, aitken_sulphate, aitken_sulphate_1d, l_fresh_soot_p, fresh_soot, fresh_soot_1d, l_aged_soot_p, aged_soot, aged_soot_1d, l_sodium_chloride_p, sodium_chloride, sodium_chloride_1d, l_seasalt_film_p, seasalt_film, seasalt_film_1d, l_seasalt_jet_p, seasalt_jet, seasalt_jet_1d, l_dust_div1_p, dust_div1, dust_div1_1d, l_dust_div2_p, dust_div2, dust_div2_1d, l_dust_div3_p, dust_div3, dust_div3_1d, l_dust_div4_p, dust_div4, dust_div4_1d, l_dust_div5_p, dust_div5, dust_div5_1d, l_dust_div6_p, dust_div6, dust_div6_1d, l_biomass_1_p, biomass_1, biomass_1_1d, l_biomass_2_p, biomass_2, biomass_2_1d, l_biogenic_p, biogenic, biogenic_1d, l_ocff_fresh_p, ocff_fresh, ocff_fresh_1d, l_ocff_aged_p, ocff_aged, ocff_aged_1d, l_delta_p, delta, delta_1d, l_murk_p, murk, murk_1d, l_nitrate_p, nitrate, nitrate_1d, l_twobindust_1_p, twobindust_1, twobindust_1_1d, l_twobindust_2_p, twobindust_2, twobindust_2_1d, l_invert_p, l_profile_last_p);
  if ((control.l_clean || control.l_clear_clean)) {
    control_clean = control;
    control_clean.l_aerosol = false;
    control_clean.l_aerosol_mode = false;
    control_clean.l_clear = control.l_clear_clean;
    control_clean.l_flux_direct_band = (diag.flux_direct_clean_band.p != nullptr);
    control_clean.l_flux_down_band = (diag.flux_down_clean_band.p != nullptr);
    control_clean.l_flux_up_band = (diag.flux_up_clean_band.p != nullptr);
    control_clean.l_flux_direct_clear_band = (diag.flux_direct_clear_clean_band.p != nullptr);
    control_clean.l_flux_down_clear_band = (diag.flux_down_clear_clean_band.p != nullptr);
    control_clean.l_flux_up_clear_band = (diag.flux_up_clear_clean_band.p != nullptr);
    control_clean.l_photolysis_rate = control.l_photolysis_rate_clean;
    control_clean.l_photolysis_rate_clear = control.l_photolysis_rate_clear_clean;
    control_clean.l_aerosol_absorption_band = false;
    control_clean.l_aerosol_scattering_band = false;
    control_clean.l_aerosol_asymmetry_band = false;
    control_clean.l_cloud_extinction = false;
    control_clean.l_cloud_absorptivity = false;
    radiance_calc(control_clean, dimen, (*spec), atm, cld, aer, bound, radout_clean);
  }
  if (((((((((((((((((((diag.heating_rate.p != nullptr) || (diag.flux_direct.p != nullptr)) || (diag.flux_down.p != nullptr)) || (diag.flux_up.p != nullptr)) || (diag.flux_direct_surf.p != nullptr)) || (diag.flux_down_surf.p != nullptr)) || (diag.flux_up_surf.p != nullptr)) || (diag.flux_direct_toa.p != nullptr)) || (diag.flux_down_toa.p != nullptr)) || (diag.flux_up_toa.p != nullptr)) || (diag.flux_up_tile.p != nullptr)) || control.l_clear) || control.l_blue_flux_surf) || control.l_aerosol_absorption_band) || control.l_aerosol_scattering_band) || control.l_aerosol_asymmetry_band) || control.l_cloud_absorptivity) || control.l_cloud_extinction)) {
    radiance_calc(control, dimen, (*spec), atm, cld, aer, bound, radout);
  }
  set_diag(diag, control, dimen, (*spec), atm, cld, (*mcica), aer, bound, radout, radout_clean, n_profile, n_layer, profile_list, n_layer_stride_p, n_tile_p, layer_heat_capacity, layer_heat_capacity_1d, l_invert_p, l_profile_last_p);
  deallocate_out(radout);
  deallocate_aer_prsc(aer);
  deallocate_aer(aer);
  deallocate_cld_mcica(cld);
  deallocate_cld_prsc(cld);
  deallocate_cld(cld);
  deallocate_bound(bound);
  deallocate_atm(atm);
  deallocate_control(control);
}

}  // namespace lfric::physics
