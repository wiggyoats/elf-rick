// cosp_kernel_mod (COSP), phases 1-2: the Socrates cloud generator and cloud diagnostics, the sunlit mask, and the
// call of the COSP library (cosp_mod.cpp: the ISCCP simulator; CALIPSO is phase 3).
#include "interfaces/socrates_interface/kernel/cosp.hpp"
#include "interfaces/socrates_interface/kernel/cosp_mod.hpp"
#include "support/kcap.hpp"
#include "interfaces/socrates_interface/socrates_setup.hpp"

#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>

#include "socrates/fio.hpp"
#include "interfaces/socrates_interface/modules/radiation_config_mod_all.hpp"
#include "interfaces/socrates_interface/modules/socrates_init_mod.hpp"
#include "socrates/modules/rad_pcf.hpp"
#include "socrates/socrates_runes.hpp"
#include "socrates/socrates_def_diag.hpp"
#include "science/physics_schemes/um/modules/cosp_config_mod.hpp"

namespace lfric::physics {

// cosp_code (cosp_kernel_mod.f90 lines 195-606)
void cosp_code(int nlayers, int n_profile, double* pressure_in_wth_p, double* temperature_in_wth_p, double* rho_in_wth_p,
               double* height_wth_p, double* pressure_in_w3_p, double* height_w3_p, double* mv_p, double* mcl_p, double* mcf_p,
               double* n_ice_p, double* radiative_cloud_fraction_p, double* liquid_fraction_p, double* frozen_fraction_p,
               double* radiative_conv_fraction_p, double* conv_liquid_fraction_p, double* conv_frozen_fraction_p,
               double* conv_liquid_mmr_p, double* conv_frozen_mmr_p, double* conv_frozen_number_p, double* sigma_ml_p,
               double* sigma_mi_p, double* cloud_drop_no_conc_p, double* ls_rain_3d_p, double* conv_rain_3d_p,
               double* conv_snow_3d_p, double* lit_fraction_p, int* rand_seed_p, int* n_cloud_layer_p, int n_subcol_gen,
               double x1r, double x2r, double x1g, double x2g, double x4g, double* sunlit_mask_p,
               double* isccp_ctp_tau_p, double* calipso_low_cloud_p,
               double* calipso_low_cloud_mask_p, double* calipso_mid_cloud_p,
               double* calipso_mid_cloud_mask_p, double* calipso_high_cloud_p,
               double* calipso_high_cloud_mask_p, double* calipso_cf_40_lvls_liq_p,
               double* calipso_cf_40_lvls_ice_p, double* calipso_cf_40_lvls_undet_p,
               double* calipso_cf_40_lvls_mask_p, double* calipso_total_backscatter_p,
               double* calipso_cfad_sr_40_lvls_p, double* cloud_thermal_absorptivity_p,
               double* cloud_solar_extinction_p, int ndf_wtheta, int undf_wtheta, int* map_wtheta_p, int ndf_w3, int undf_w3,
               int* map_w3_p, int ndf_2d, int undf_2d, int* map_2d_p, int ndf_ptau, int undf_ptau, int* map_ptau_p, int ndf_40,
               int undf_40, int* map_40_p, int ndf_subcol, int undf_subcol, int* map_subcol_p, int ndf_atb40, int undf_atb40,
               int* map_atb40_p) {
  using radiation_config_mod_all::i_cloud_ice_type_lw;
  using radiation_config_mod_all::i_cloud_liq_type_lw;
  using radiation_config_mod_all::i_cloud_ice_type_sw;
  using radiation_config_mod_all::i_cloud_liq_type_sw;
  using radiation_config_mod_all::cloud_vertical_decorr;
  using radiation_config_mod_all::constant_droplet_effective_radius;
  using radiation_config_mod_all::liu_aparam;
  using radiation_config_mod_all::liu_bparam;
  using socrates_init_mod::i_cloud_representation;
  using socrates_init_mod::i_overlap;
  using socrates_init_mod::i_drop_re;
  const auto& ip_source_thermal = rad_pcf::ip_infra_red;
  const auto& ip_source_illuminate = rad_pcf::ip_solar;
  Fa<double, 1> pressure_in_wth(pressure_in_wth_p, 1, undf_wtheta);
  Fa<double, 1> temperature_in_wth(temperature_in_wth_p, 1, undf_wtheta);
  Fa<double, 1> rho_in_wth(rho_in_wth_p, 1, undf_wtheta);
  Fa<double, 1> height_wth(height_wth_p, 1, undf_wtheta);
  Fa<double, 1> mv(mv_p, 1, undf_wtheta);
  Fa<double, 1> mcl(mcl_p, 1, undf_wtheta);
  Fa<double, 1> mcf(mcf_p, 1, undf_wtheta);
  Fa<double, 1> n_ice(n_ice_p, 1, undf_wtheta);
  Fa<double, 1> radiative_cloud_fraction(radiative_cloud_fraction_p, 1, undf_wtheta);
  Fa<double, 1> liquid_fraction(liquid_fraction_p, 1, undf_wtheta);
  Fa<double, 1> frozen_fraction(frozen_fraction_p, 1, undf_wtheta);
  Fa<double, 1> radiative_conv_fraction(radiative_conv_fraction_p, 1, undf_wtheta);
  Fa<double, 1> conv_liquid_fraction(conv_liquid_fraction_p, 1, undf_wtheta);
  Fa<double, 1> conv_frozen_fraction(conv_frozen_fraction_p, 1, undf_wtheta);
  Fa<double, 1> conv_liquid_mmr(conv_liquid_mmr_p, 1, undf_wtheta);
  Fa<double, 1> conv_frozen_mmr(conv_frozen_mmr_p, 1, undf_wtheta);
  Fa<double, 1> conv_frozen_number(conv_frozen_number_p, 1, undf_wtheta);
  Fa<double, 1> sigma_ml(sigma_ml_p, 1, undf_wtheta);
  Fa<double, 1> sigma_mi(sigma_mi_p, 1, undf_wtheta);
  Fa<double, 1> cloud_drop_no_conc(cloud_drop_no_conc_p, 1, undf_wtheta);
  Fa<double, 1> ls_rain_3d(ls_rain_3d_p, 1, undf_wtheta);
  Fa<double, 1> conv_rain_3d(conv_rain_3d_p, 1, undf_wtheta);
  Fa<double, 1> conv_snow_3d(conv_snow_3d_p, 1, undf_wtheta);
  Fa<double, 1> pressure_in_w3(pressure_in_w3_p, 1, undf_w3);
  Fa<double, 1> height_w3(height_w3_p, 1, undf_w3);
  Fa<double, 1> lit_fraction(lit_fraction_p, 1, undf_2d);
  Fa<int, 1> rand_seed(rand_seed_p, 1, undf_2d);
  Fa<int, 1> n_cloud_layer(n_cloud_layer_p, 1, undf_2d);
  Fa<int, 2> map_wtheta(map_wtheta_p, 1, ndf_wtheta, 1, n_profile);
  Fa<int, 2> map_w3(map_w3_p, 1, ndf_w3, 1, n_profile);
  Fa<int, 2> map_2d(map_2d_p, 1, ndf_2d, 1, n_profile);
  Fa<int, 2> map_ptau(map_ptau_p, 1, ndf_ptau, 1, n_profile);
  Fa<int, 2> map_40(map_40_p, 1, ndf_40, 1, n_profile);
  Fa<int, 2> map_subcol(map_subcol_p, 1, ndf_subcol, 1, n_profile);
  Fa<int, 2> map_atb40(map_atb40_p, 1, ndf_atb40, 1, n_profile);
  (void)undf_ptau; (void)undf_40; (void)undf_subcol; (void)undf_atb40;
  (void)ls_rain_3d;
  (void)conv_rain_3d;
  (void)conv_snow_3d;

  // Set indexing
  const int wth_0 = map_wtheta(1, 1);
  const int wth_1 = map_wtheta(1, 1) + 1;
  const int wth_last = map_wtheta(1, 1) + n_profile * (nlayers + 1) - 1;
  const int w3_1 = map_w3(1, 1);
  const int w3_last = map_w3(1, 1) + n_profile * nlayers - 1;
  const int twod_1 = map_2d(1, 1);
  const int twod_last = map_2d(1, 1) + n_profile - 1;
  const int ptau_1 = map_ptau(1, 1);
  const int c40_1 = map_40(1, 1);
  const int subcol_0 = map_subcol(1, 1);
  const int atb40_1 = map_atb40(1, 1);
  (void)w3_last;

  // The LW diagnostic output of runes
  strdiag lw_diag, sw_diag;
  lw_diag.n_subcol_cloud.allocate(1, n_profile);
  lw_diag.liq_subcol_scaling.allocate(1, nlayers, 1, n_subcol_gen, 1, n_profile);
  lw_diag.total_cloud_fraction.allocate(1, nlayers, 1, n_profile);
  lw_diag.liq_dim.allocate(1, nlayers, 1, n_profile);
  lw_diag.liq_part_frac.allocate(1, nlayers, 1, n_profile);
  lw_diag.liq_incloud_mmr.allocate(1, nlayers, 1, n_profile);
  lw_diag.ice_re.allocate(1, nlayers, 1, n_profile);
  lw_diag.ice_part_frac.allocate(1, nlayers, 1, n_profile);
  lw_diag.ice_incloud_mmr.allocate(1, nlayers, 1, n_profile);

  // Diagnose cloud absorptivity at 11 micron
  lw_diag.cloud_absorptivity_wavelength = 11.0e-6;
  if (cloud_thermal_absorptivity_p) {
    lw_diag.cloud_thermal_absorptivity.point(Fa<double, 2>(cloud_thermal_absorptivity_p + (wth_0 - 1), 0, nlayers, 1, n_profile));
  } else {
    lw_diag.cloud_thermal_absorptivity.allocate(0, nlayers, 1, n_profile);
  }

  // The profiles with k cloud layers, in order
  Fal<int, 1> profile_list;
  int k = 0;
  int n_profile_list = 0;
  int n_subcol_gen_v = n_subcol_gen;
  auto pack_profiles = [&](int kk) {
    std::vector<int> pk;
    for (int l = 1; l <= n_profile; ++l)
      if (n_cloud_layer(twod_1 + l - 1) == kk) pk.push_back(l);
    profile_list.allocate(1, int(pk.size()));
    for (std::size_t q = 0; q < pk.size(); ++q) profile_list(int(q) + 1) = pk[q];
    return fsize(profile_list);
  };

  // Run the Socrates cloud generator and calculate cloud diagnostics from LW
  for (k = 0; k <= nlayers; ++k) {
    n_profile_list = pack_profiles(k);
    if (n_profile_list > 0) {
      runes(n_profile_list, nlayers, lw_diag, nullptr, tmpaddr(std::string("lw")), nullptr, profile_list, tmpaddr(static_cast<int>((nlayers + 1))), nullptr, &k, nullptr, nullptr, nullptr, &n_subcol_gen_v, Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), pressure_in_wth.sec<1>(RG(wth_1, wth_last, 1)), temperature_in_wth.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), rho_in_wth.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, Fa<double, 1>(), Fa<double, 2>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), nullptr, Fa<double, 1>(), nullptr, nullptr, Fa<double, 2>(), Fa<double, 2>(), Fa<double, 1>(), Fa<double, 1>(), nullptr, Fa<lg, 1>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 3>(), Fa<double, 3>(), Fa<double, 3>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), radiative_cloud_fraction.sec<1>(RG(wth_1, wth_last, 1)), radiative_conv_fraction.sec<1>(RG(wth_1, wth_last, 1)), liquid_fraction.sec<1>(RG(wth_1, wth_last, 1)), frozen_fraction.sec<1>(RG(wth_1, wth_last, 1)), conv_liquid_fraction.sec<1>(RG(wth_1, wth_last, 1)), conv_frozen_fraction.sec<1>(RG(wth_1, wth_last, 1)), mcl.sec<1>(RG(wth_1, wth_last, 1)), mcf.sec<1>(RG(wth_1, wth_last, 1)), conv_liquid_mmr.sec<1>(RG(wth_1, wth_last, 1)), conv_frozen_mmr.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), sigma_ml.sec<1>(RG(wth_1, wth_last, 1)), sigma_mi.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), cloud_drop_no_conc.sec<1>(RG(wth_1, wth_last, 1)), n_ice.sec<1>(RG(wth_1, wth_last, 1)), cloud_drop_no_conc.sec<1>(RG(wth_1, wth_last, 1)), conv_frozen_number.sec<1>(RG(wth_1, wth_last, 1)), tmpaddr(static_cast<double>(constant_droplet_effective_radius)), tmpaddr(static_cast<double>(constant_droplet_effective_radius)), tmpaddr(static_cast<double>(cloud_vertical_decorr)), tmpaddr(static_cast<double>(cloud_vertical_decorr)), nullptr, tmpaddr(static_cast<double>(liu_aparam)), tmpaddr(static_cast<double>(liu_bparam)), Fa<double, 2>(), Fa<double, 1>(), tmpaddr(static_cast<int>(ip_source_thermal)), nullptr, nullptr, tmpaddr(static_cast<int>(i_cloud_representation)), tmpaddr(static_cast<int>(i_overlap)), tmpaddr(static_cast<int>(rad_pcf::ip_mcica)), nullptr, nullptr, tmpaddr(static_cast<int>(i_cloud_liq_type_lw)), tmpaddr(static_cast<int>(i_cloud_liq_type_lw)), tmpaddr(static_cast<int>(i_cloud_ice_type_lw)), tmpaddr(static_cast<int>(i_cloud_ice_type_lw)), tmpaddr(static_cast<int>(i_drop_re)), rand_seed.sec<1>(RG(twod_1, twod_last, 1)), nullptr, tmpaddr(static_cast<lg>(true)), nullptr, Fa<double, 3>(), Fa<double, 4>(), Fa<double, 4>(), Fa<double, 4>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), tmpaddr(static_cast<lg>(true)), tmpaddr(static_cast<lg>(true)), nullptr, nullptr);
    }
  }

  // Set pointers for SW diagnostic output from runes call
  if (cloud_solar_extinction_p) {
    sw_diag.cloud_solar_extinction.point(Fa<double, 2>(cloud_solar_extinction_p + (wth_0 - 1), 0, nlayers, 1, n_profile));
  } else {
    sw_diag.cloud_solar_extinction.allocate(0, nlayers, 1, n_profile);
  }

  // Calculate cloud diagnostics from SW
  for (k = 0; k <= nlayers; ++k) {
    n_profile_list = pack_profiles(k);
    if (n_profile_list > 0) {
      runes(n_profile_list, nlayers, sw_diag, nullptr, tmpaddr(std::string("sw")), nullptr, profile_list, tmpaddr(static_cast<int>((nlayers + 1))), nullptr, &k, nullptr, nullptr, nullptr, nullptr, Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), pressure_in_wth.sec<1>(RG(wth_1, wth_last, 1)), temperature_in_wth.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), rho_in_wth.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, Fa<double, 1>(), Fa<double, 2>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), nullptr, Fa<double, 1>(), nullptr, nullptr, Fa<double, 2>(), Fa<double, 2>(), Fa<double, 1>(), Fa<double, 1>(), nullptr, Fa<lg, 1>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 3>(), Fa<double, 3>(), Fa<double, 3>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), Fa<double, 2>(), radiative_cloud_fraction.sec<1>(RG(wth_1, wth_last, 1)), radiative_conv_fraction.sec<1>(RG(wth_1, wth_last, 1)), liquid_fraction.sec<1>(RG(wth_1, wth_last, 1)), frozen_fraction.sec<1>(RG(wth_1, wth_last, 1)), conv_liquid_fraction.sec<1>(RG(wth_1, wth_last, 1)), conv_frozen_fraction.sec<1>(RG(wth_1, wth_last, 1)), mcl.sec<1>(RG(wth_1, wth_last, 1)), mcf.sec<1>(RG(wth_1, wth_last, 1)), conv_liquid_mmr.sec<1>(RG(wth_1, wth_last, 1)), conv_frozen_mmr.sec<1>(RG(wth_1, wth_last, 1)), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), cloud_drop_no_conc.sec<1>(RG(wth_1, wth_last, 1)), n_ice.sec<1>(RG(wth_1, wth_last, 1)), cloud_drop_no_conc.sec<1>(RG(wth_1, wth_last, 1)), conv_frozen_number.sec<1>(RG(wth_1, wth_last, 1)), tmpaddr(static_cast<double>(constant_droplet_effective_radius)), tmpaddr(static_cast<double>(constant_droplet_effective_radius)), tmpaddr(static_cast<double>(cloud_vertical_decorr)), tmpaddr(static_cast<double>(cloud_vertical_decorr)), nullptr, tmpaddr(static_cast<double>(liu_aparam)), tmpaddr(static_cast<double>(liu_bparam)), Fa<double, 2>(), Fa<double, 1>(), tmpaddr(static_cast<int>(ip_source_illuminate)), nullptr, nullptr, tmpaddr(static_cast<int>(i_cloud_representation)), tmpaddr(static_cast<int>(i_overlap)), tmpaddr(static_cast<int>(rad_pcf::ip_homogeneous)), nullptr, nullptr, tmpaddr(static_cast<int>(i_cloud_liq_type_sw)), tmpaddr(static_cast<int>(i_cloud_liq_type_sw)), tmpaddr(static_cast<int>(i_cloud_ice_type_sw)), tmpaddr(static_cast<int>(i_cloud_ice_type_sw)), tmpaddr(static_cast<int>(i_drop_re)), Fa<int, 1>(), nullptr, tmpaddr(static_cast<lg>(true)), nullptr, Fa<double, 3>(), Fa<double, 4>(), Fa<double, 4>(), Fa<double, 4>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 1>(), Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), nullptr, Fa<double, 2>(), Fa<double, 1>(), tmpaddr(static_cast<lg>(true)), tmpaddr(static_cast<lg>(true)), nullptr, nullptr);
    }
  }

  // Set COSP inputs: element (level, profile) of a Wtheta field (levels 0..nlayers) or a W3 field (levels 1..nlayers)
  auto wth = [&](const Fa<double, 1>& f, int lev, int l) { return f(wth_0 + lev + (l - 1) * (nlayers + 1)); };
  auto w3 = [&](const Fa<double, 1>& f, int lev, int l) { return f(w3_1 + (lev - 1) + (l - 1) * nlayers); };
  std::vector<double> d_mass(std::size_t(nlayers) * n_profile), t_surf(n_profile), p_surf(n_profile),
      hgt_surf(n_profile);
  std::vector<double> sunlit_local;
  double* cosp_sunlit = sunlit_mask_p ? sunlit_mask_p + (twod_1 - 1) : (sunlit_local.assign(n_profile, 0.0), sunlit_local.data());
  for (int l = 1; l <= n_profile; ++l) {
    auto dm = [&](int lev) -> double& { return d_mass[std::size_t(lev - 1) + std::size_t(l - 1) * nlayers]; };
    dm(1) = wth(rho_in_wth, 1, l) * (w3(height_w3, 2, l) - wth(height_wth, 0, l));
    for (int lev = 2; lev <= nlayers - 1; ++lev) dm(lev) = wth(rho_in_wth, lev, l) * (w3(height_w3, lev + 1, l) - w3(height_w3, lev, l));
    dm(nlayers) = wth(rho_in_wth, nlayers, l) * 2.0 * (wth(height_wth, nlayers, l) - w3(height_w3, nlayers, l));

    t_surf[l - 1] = wth(temperature_in_wth, 0, l);
    p_surf[l - 1] = wth(pressure_in_wth, 0, l);
    hgt_surf[l - 1] = wth(height_wth, 0, l);

    if (lit_fraction(twod_1 + l - 1) > 0.0) cosp_sunlit[l - 1] = 1.0;
    else cosp_sunlit[l - 1] = 0.0;
  }

  // Set COSP diagnostics (the cospdiag pointers); a diagnostic that is not sampled stays null
  cosp_mod::CospDiag cosp_diag;
  cosp_diag.n_subcol_gen = n_subcol_gen;
  if (calipso_low_cloud_p) cosp_diag.calipso_low_level_cl = calipso_low_cloud_p + (twod_1 - 1);
  if (calipso_low_cloud_mask_p) cosp_diag.calipso_low_level_cl_mask = calipso_low_cloud_mask_p + (twod_1 - 1);
  if (calipso_mid_cloud_p) cosp_diag.calipso_mid_level_cl = calipso_mid_cloud_p + (twod_1 - 1);
  if (calipso_mid_cloud_mask_p) cosp_diag.calipso_mid_level_cl_mask = calipso_mid_cloud_mask_p + (twod_1 - 1);
  if (calipso_high_cloud_p) cosp_diag.calipso_high_level_cl = calipso_high_cloud_p + (twod_1 - 1);
  if (calipso_high_cloud_mask_p) cosp_diag.calipso_high_level_cl_mask = calipso_high_cloud_mask_p + (twod_1 - 1);
  if (isccp_ctp_tau_p) cosp_diag.ctp_tau_histogram = isccp_ctp_tau_p + (ptau_1 - 1);
  if (calipso_cf_40_lvls_liq_p) cosp_diag.calipso_cf_40_liq = calipso_cf_40_lvls_liq_p + (c40_1 - 1);
  if (calipso_cf_40_lvls_ice_p) cosp_diag.calipso_cf_40_ice = calipso_cf_40_lvls_ice_p + (c40_1 - 1);
  if (calipso_cf_40_lvls_undet_p) cosp_diag.calipso_cf_40_undet = calipso_cf_40_lvls_undet_p + (c40_1 - 1);
  if (calipso_cf_40_lvls_mask_p) cosp_diag.calipso_cf_40_mask = calipso_cf_40_lvls_mask_p + (c40_1 - 1);
  if (calipso_cfad_sr_40_lvls_p) cosp_diag.calipso_cfad_sr_40 = calipso_cfad_sr_40_lvls_p + (atb40_1 - 1);
  if (calipso_total_backscatter_p) cosp_diag.calipso_tot_backscatter = calipso_total_backscatter_p + (subcol_0 - 1);

  // The integration's input captures (LFRIC_COSP_PHASE1_ONLY) stop here
  if (std::getenv("LFRIC_COSP_PHASE1_ONLY")) return;

  // COSP inputs as (level, profile) views
  const Fa<double, 2> p_full_levels(pressure_in_wth_p + (wth_0 - 1), 0, nlayers, 1, n_profile);
  const Fa<double, 2> p_half_levels(pressure_in_w3_p + (w3_1 - 1), 1, nlayers, 1, n_profile);
  const Fa<double, 2> hgt_full_levels(height_wth_p + (wth_0 - 1), 0, nlayers, 1, n_profile);
  const Fa<double, 2> hgt_half_levels(height_w3_p + (w3_1 - 1), 1, nlayers, 1, n_profile);
  const Fa<double, 2> t_full_levels(temperature_in_wth_p + (wth_0 - 1), 0, nlayers, 1, n_profile);
  const Fa<double, 2> q_full_levels(mv_p + (wth_0 - 1), 0, nlayers, 1, n_profile);
  const Fa<double, 2> cosp_crain(conv_rain_3d_p + (wth_0 - 1), 0, nlayers, 1, n_profile);
  const Fa<double, 2> cosp_csnow(conv_snow_3d_p + (wth_0 - 1), 0, nlayers, 1, n_profile);
  const Fa<double, 2> d_mass_v(d_mass.data(), 1, nlayers, 1, n_profile);
  const Fa<double, 1> t_surf_v(t_surf.data(), 1, n_profile), p_surf_v(p_surf.data(), 1, n_profile),
      hgt_surf_v(hgt_surf.data(), 1, n_profile), cosp_sunlit_v(cosp_sunlit, 1, n_profile);

  // Run COSP
  for (k = 0; k <= nlayers; ++k) {
    n_profile_list = pack_profiles(k);
    const int n_subcol_cosp = (k == 0) ? 1 : n_subcol_gen;
    if (n_profile_list > 0) {
      cosp_mod::cosp(nlayers, n_profile_list, n_subcol_cosp, k, lw_diag.n_subcol_cloud, p_full_levels, p_half_levels,
                     hgt_full_levels, hgt_half_levels, d_mass_v, t_full_levels, q_full_levels, lw_diag.total_cloud_fraction,
                     lw_diag.liq_incloud_mmr, lw_diag.ice_incloud_mmr, cosp_crain, cosp_csnow, lw_diag.liq_dim,
                     lw_diag.ice_re, sw_diag.cloud_solar_extinction, lw_diag.cloud_thermal_absorptivity,
                     lw_diag.liq_part_frac, lw_diag.ice_part_frac, lw_diag.liq_subcol_scaling, t_surf_v, p_surf_v,
                     hgt_surf_v, cosp_sunlit_v, x1r, x1g, x2r, x2g, x4g, cosp_diag, profile_list);
    }
  }
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  socrates_setup::init(ctx.config, r.i4s("ncell_2d_no_halos"));
  cosp_config_mod::init(ctx.config);
  // (a diagnostic that is not sampled is a one-value field: the Fortran's empty_real_data)
  auto diag = [&](const char* n) -> double* { return r.get(n).count() == 1 ? nullptr : r.r8(n); };
  cosp_code(r.i4s("nlayers_pressure_in_wth"), r.i4s("ncell_2d_no_halos"), r.r8("pressure_in_wth_data"),
            r.r8("temperature_in_wth_data"), r.r8("rho_in_wth_data"), r.r8("height_wth_data"), r.r8("pressure_in_w3_data"),
            r.r8("height_w3_data"), r.r8("mr_data"), r.r8("mr_1_data"), r.r8("mr_ice_data"), r.r8("n_ice_data"),
            r.r8("radiative_cloud_fraction_data"), r.r8("liquid_fraction_data"), r.r8("frozen_fraction_data"),
            r.r8("radiative_conv_fraction_data"), r.r8("conv_liquid_fraction_data"), r.r8("conv_frozen_fraction_data"),
            r.r8("conv_liquid_mmr_data"), r.r8("conv_frozen_mmr_data"), r.r8("conv_frozen_number_data"),
            r.r8("sigma_ml_data"), r.r8("sigma_mi_data"), r.r8("cloud_drop_no_conc_data"), r.r8("ls_rain_3d_data"),
            r.r8("conv_rain_3d_data"), r.r8("conv_snow_3d_data"), r.r8("lit_fraction_cosp_data"), r.i4("rand_seed_data"),
            r.i4("n_cloud_layer_data"), r.i4s("n_subcol_gen"), r.r8s("cosp_x1r"), r.r8s("cosp_x2r"), r.r8s("cosp_x1g"),
            r.r8s("cosp_x2g"), r.r8s("cosp_x4g"), diag("sunlit_mask_data"), diag("isccp_ctp_tau_data"),
            diag("calipso_low_cloud_data"), diag("calipso_low_cloud_mask_data"), diag("calipso_mid_cloud_data"),
            diag("calipso_mid_cloud_mask_data"), diag("calipso_high_cloud_data"), diag("calipso_high_cloud_mask_data"),
            diag("calipso_cf_40_lvls_liq_data"), diag("calipso_cf_40_lvls_ice_data"), diag("calipso_cf_40_lvls_undet_data"),
            diag("calipso_cf_40_lvls_mask_data"), diag("calipso_total_backscatter_data"),
            diag("calipso_cfad_sr_40_lvls_data"), diag("cloud_thermal_absorptivity_data"),
            diag("cloud_solar_extinction_data"), r.i4s("ndf_wtheta"), r.i4s("undf_wtheta"), r.i4("map_wtheta"),
            r.i4s("ndf_w3"), r.i4s("undf_w3"), r.i4("map_w3"), r.i4s("ndf_a1_lt_fn_cp"), r.i4s("undf_a1_lt_fn_cp"),
            r.i4("map_a1_lt_fn_cp"), r.i4s("ndf_ads2_isccp_ctp_tau"), r.i4s("undf_ads2_isccp_ctp_tau"),
            r.i4("map_ads2_isccp_ctp_tau"), r.i4s("ndf_a3_co_cf_40_ls_lq"), r.i4s("undf_a3_co_cf_40_ls_lq"),
            r.i4("map_a3_co_cf_40_ls_lq"), r.i4s("ndf_a4_co_tl_br"), r.i4s("undf_a4_co_tl_br"), r.i4("map_a4_co_tl_br"),
            r.i4s("ndf_a5_co_cd_sr_40_ls"), r.i4s("undf_a5_co_cd_sr_40_ls"), r.i4("map_a5_co_cd_sr_40_ls"));
}

}  // namespace

LFRIC_KCAP_KERNEL("cosp", run);

}  // namespace lfric::physics
