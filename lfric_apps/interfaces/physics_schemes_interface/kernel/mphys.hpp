#pragma once
#include <cstdint>

namespace lfric::physics {

// mphys_kernel_mod: mphys_code (arguments as the Fortran; the optional diagnostic fields that LFRic
// leaves as the empty field are nullptr). map_* are (ndf, seg_len) dofmaps, 1-based dof numbers.
void mphys_code(int32_t nlayers, int32_t seg_len, const double* mv_wth, const double* ml_wth, const double* ms_wth,
                const double* mr_wth, const double* mg_wth, const double* cf_wth, const double* cfl_wth,
                const double* cff_wth, const double* u_in_w3, const double* v_in_w3, const double* theta_in_wth,
                const double* exner_in_wth, const double* wetrho_in_w3, const double* dry_rho_in_w3,
                const double* height_w3, const double* height_wth, const double* cloud_drop_no_conc, double* murk,
                const double* sd_orog, double* dmv_wth, double* dml_wth, double* dms_wth, double* dmr_wth,
                double* dmg_wth, double* ls_rain_2d, double* ls_snow_2d, double* ls_graup_2d, double* lsca_2d,
                double* precfrac, double* ls_rain_3d, double* ls_snow_3d, double* autoconv, double* accretion,
                double* rim_cry, double* rim_agg, double* dtheta, double* dcfl_wth, double* dcff_wth,
                double* dbcf_wth, const double* f_arr_wth, const double* tnuc, double* superc_liq_wth,
                double* superc_rain_wth, double* sfwater, double* sfrain, double* sfsnow, double* refl_tot,
                double* refl_1km, double* conv_ppn_frac, int32_t ndf_wth, int32_t undf_wth, const int32_t* map_wth,
                int32_t ndf_w3, int32_t undf_w3, const int32_t* map_w3, int32_t ndf_2d, int32_t undf_2d,
                const int32_t* map_2d, int32_t ndf_farr, int32_t undf_farr, const int32_t* map_farr);

}  // namespace lfric::physics
