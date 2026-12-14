#pragma once

namespace lfric::physics {

// cosp_kernel_mod: cosp_code (arguments as the Fortran). A diagnostic that is not sampled is a null pointer (the
// Fortran's empty_real_data). The two Socrates cloud-generator calls and the kernel's own outputs (sunlit_mask,
// cloud_thermal_absorptivity, cloud_solar_extinction), then the COSP library call (cosp_mod.cpp): ISCCP is ported
// (phase 2); with a CALIPSO diagnostic requested it throws unless LFRIC_COSP_PHASE2_ONLY is set (CALIPSO outputs are
// then left unfilled; phase 3). LFRIC_COSP_PHASE1_ONLY returns before the library call (input captures).
void cosp_code(int nlayers, int n_profile, double* pressure_in_wth, double* temperature_in_wth, double* rho_in_wth,
               double* height_wth, double* pressure_in_w3, double* height_w3, double* mv, double* mcl, double* mcf,
               double* n_ice, double* radiative_cloud_fraction, double* liquid_fraction, double* frozen_fraction,
               double* radiative_conv_fraction, double* conv_liquid_fraction, double* conv_frozen_fraction,
               double* conv_liquid_mmr, double* conv_frozen_mmr, double* conv_frozen_number, double* sigma_ml,
               double* sigma_mi, double* cloud_drop_no_conc, double* ls_rain_3d, double* conv_rain_3d,
               double* conv_snow_3d, double* lit_fraction, int* rand_seed, int* n_cloud_layer, int n_subcol_gen,
               double x1r, double x2r, double x1g, double x2g, double x4g, double* sunlit_mask, double* isccp_ctp_tau,
               double* calipso_low_cloud, double* calipso_low_cloud_mask, double* calipso_mid_cloud,
               double* calipso_mid_cloud_mask, double* calipso_high_cloud, double* calipso_high_cloud_mask,
               double* calipso_cf_40_lvls_liq, double* calipso_cf_40_lvls_ice, double* calipso_cf_40_lvls_undet,
               double* calipso_cf_40_lvls_mask, double* calipso_total_backscatter, double* calipso_cfad_sr_40_lvls,
               double* cloud_thermal_absorptivity, double* cloud_solar_extinction, int ndf_wtheta, int undf_wtheta,
               int* map_wtheta, int ndf_w3, int undf_w3, int* map_w3, int ndf_2d, int undf_2d, int* map_2d, int ndf_ptau,
               int undf_ptau, int* map_ptau, int ndf_40, int undf_40, int* map_40, int ndf_subcol, int undf_subcol,
               int* map_subcol, int ndf_atb40, int undf_atb40, int* map_atb40);

}  // namespace lfric::physics
