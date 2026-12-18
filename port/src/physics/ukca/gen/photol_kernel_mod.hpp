// photol_kernel_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void photol_code(int nlayers, int seg_len, double* photol_rates_p, int current_time_year, int current_time_month, int current_time_day, int current_time_hour, int current_time_minute, int current_time_second, int current_time_daynum, int previous_time_hour, int previous_time_minute, int previous_time_second, double* o3_p, double* theta_wth_p, double* exner_in_wth_p, double* height_wth_p, double* m_cl_n_p, double* m_cf_n_p, double* rel_humid_frac_p, double* conv_cloud_amount_p, double* area_cloud_frac_p, double* sulp_accum_p, double* sulp_aitken_p, double* aod_sulp_accum_p, double* aod_sulp_aitken_p, double* photol_rad_jo2_p, double* photol_rad_jo2b_p, double* height_w3_p, double* exner_in_w3_p, double* tile_fraction_p, double* latitude_p, double* longitude_p, double* sin_stellar_declination_rts_p, double* stellar_eqn_of_time_rts_p, double* conv_cloud_lwp_p, double* surf_albedo_p, double* conv_cloud_base_p, double* conv_cloud_top_p, int ndf_nphot, int undf_nphot, int* map_nphot_p, int ndf_wth, int undf_wth, int* map_wth_p, int ndf_w3, int undf_w3, int* map_w3_p, int ndf_tile, int undf_tile, int* map_tile_p, int ndf_2d, int undf_2d, int* map_2d_p);
void append_fieldname(int& x, std::string fldname_in, V1<std::string> fldnames_avail_v);

}  // namespace lfric::physics::uk
