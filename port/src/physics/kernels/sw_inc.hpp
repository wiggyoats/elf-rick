// sw_inc_kernel_mod (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void sw_inc_code(int nlayers, int n_profile, double* sw_heating_rate_rts_p, double* sw_down_surf_rts_p, double* sw_direct_surf_rts_p, double* sw_down_blue_surf_rts_p, double* sw_direct_blue_surf_rts_p, double* sw_up_surf_rts_p, double* sw_up_toa_rts_p, double* sw_direct_toa_rts_p, double* sw_up_tile_rts_p, double* sw_up_blue_tile_rts_p, double* sw_heating_rate_rtsi_p, double* sw_down_surf_rtsi_p, double* sw_direct_surf_rtsi_p, double* sw_down_blue_surf_rtsi_p, double* sw_direct_blue_surf_rtsi_p, double* sw_up_surf_rtsi_p, double* sw_up_toa_rtsi_p, double* sw_direct_toa_rtsi_p, double* sw_up_tile_rtsi_p, double* sw_up_blue_tile_rtsi_p, double* rho_in_wth_p, double* pressure_in_wth_p, double* temperature_in_wth_p, double* d_mass_p, double* layer_heat_capacity_p, double* cos_zenith_angle_rts_p, double* lit_fraction_rts_p, double* stellar_irradiance_rts_p, double* orographic_correction_rts_p, double* h2o_p, double* co2_p, double* o3_p, double* n2o_p, double* co_p, double* ch4_p, double* o2_p, double* so2_p, double* nh3_p, double* n2_p, double* h2_p, double* he_p, double* hcn_p, double* cs_p, double* potassium_p, double* li_p, double* na_p, double* rb_p, double* tio_p, double* vo_p, double* mcl_p, double* mcf_p, double* n_ice_p, double* conv_frozen_number_p, double* conv_liquid_mmr_p, double* conv_frozen_mmr_p, double* radiative_cloud_fraction_p, double* radiative_conv_fraction_p, double* liquid_fraction_p, double* frozen_fraction_p, double* conv_liquid_fraction_p, double* conv_frozen_fraction_p, double* sigma_ml_p, double* sigma_mi_p, double* cloud_drop_no_conc_p, int* rand_seed_p, int* n_cloud_layer_p, double* tile_fraction_p, double* tile_swinc_direct_albedo_p, double* tile_swinc_diffuse_albedo_p, double* sulphuric_p, lg rad_this_tstep, int ndf_wth, int undf_wth, int* map_wth_p, int ndf_2d, int undf_2d, int* map_2d_p, int ndf_tile, int undf_tile, int* map_tile_p, int ndf_itile, int undf_itile, int* map_itile_p);

}  // namespace lfric::physics
