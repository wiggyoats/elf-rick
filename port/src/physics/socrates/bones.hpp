// bones (socrates_bones.f90): the grey-emissivity surface-temperature correction
// used by lw_mts/sw_mts on the non-radiation timesteps. Only the grey-emissivity
// path (profile-last 1d tiles), which is what lw_mts calls, is ported here.
#pragma once

namespace lfric::physics {

void bones_grey_emis_1d(int n_profile, int n_layer, int stride_layer, int n_tile, bool l_last,
                        const double* grey_albedo_tile_1d, const double* frac_tile_1d,
                        const double* t_tile_1d,
                        const double* heating_rate_1d_rts, double* heating_rate_1d_mts,
                        const double* flux_down_surf_rts, double* flux_down_surf_mts,
                        const double* flux_up_surf_rts, double* flux_up_surf_mts,
                        const double* flux_up_toa_rts, double* flux_up_toa_mts,
                        double* flux_up_tile_1d_mts);

// Solar-zenith-angle (+ transmission / orographic) correction (sw_mts).
void bones_solar_1d(int n_profile, int n_layer, int stride_layer, int n_tile, bool l_last,
                    const double* cos_zen_rts, const double* lit_frac_rts, const double* cos_zen_mts,
                    const double* lit_frac_mts, bool l_trans_zen_correction, bool l_orog_corr,
                    const double* orog_corr_rts,
                    const double* heating_rate_1d_rts, double* heating_rate_1d_mts,
                    const double* flux_up_tile_1d_rts, double* flux_up_tile_1d_mts,
                    const double* flux_up_blue_tile_1d_rts, double* flux_up_blue_tile_1d_mts,
                    const double* flux_direct_toa_rts, double* flux_direct_toa_mts,
                    const double* flux_up_toa_rts, double* flux_up_toa_mts,
                    const double* flux_direct_surf_rts, double* flux_direct_surf_mts,
                    const double* flux_down_surf_rts, double* flux_down_surf_mts,
                    const double* flux_up_surf_rts, double* flux_up_surf_mts,
                    const double* flux_direct_blue_surf_rts, double* flux_direct_blue_surf_mts,
                    const double* flux_down_blue_surf_rts, double* flux_down_blue_surf_mts);

}  // namespace lfric::physics
