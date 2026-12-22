// bl_imp2_kernel_mod (lfric_atm).
#pragma once
#include <cstdint>

#include "infrastructure/namelist.hpp"

namespace lfric::physics {

void bl_imp2_code(int32_t nlayers, int32_t seg_len, int32_t outer, int32_t loop, const double* wetrho_in_wth,
                  const double* exner_in_w3, const double* exner_in_wth, const double* theta_latest,
                  const double* height_w3, const double* height_wth, const int32_t* ntml_2d,
                  const int32_t* cumulus_2d, double* dtheta_bl, const double* diss_u, const double* diss_v,
                  double* m_v, double* m_cl, const double* m_ci, double* m_s, double* cf_area, double* cf_ice,
                  double* cf_liq, double* cf_bulk, double* cca, double* ccw, const double* rh_crit_wth,
                  const double* dsldzm, const double* mix_len_bm, const double* wvar, const double* gradrinr,
                  const double* tau_dec_bm, const double* tau_hom_bm, const double* tau_mph_bm, double* rhokh_bl,
                  const double* bq_bl, const double* bt_bl, double* moist_flux_bl, double* heat_flux_bl,
                  const double* dtrdz_tq_bl, const double* rdz_tq_bl, const double* thetal_inc_leonard_wth,
                  const double* mt_inc_leonard_wth, double* z_lcl, const double* inv_depth,
                  const double* qcl_at_inv_top, const double* zh_nonloc, const double* zh_2d, const double* zhsc_2d,
                  const int32_t* bl_type_ind, double* dqw_wth, double* dtl_wth, const double* dqw_nt_wth,
                  const double* dtl_nt_wth, double* qw_wth, double* tl_wth, const double* ct_ctq_wth,
                  double* fqw_star_w3, double* ftl_star_w3, int32_t ndf_wth, int32_t undf_wth,
                  const int32_t* map_wth, int32_t ndf_w3, int32_t undf_w3, const int32_t* map_w3, int32_t ndf_2d,
                  int32_t undf_2d, const int32_t* map_2d, int32_t ndf_bl, int32_t undf_bl, const int32_t* map_bl);

// Whether bl_imp2 runs on the device with this configuration (LFRIC_BL2_DEVICE=1): bl_imp then leaves the fields that only
// bl_imp2 reads there.
bool bl_imp2_runs_on_device(const NamelistFile& nml);

}  // namespace lfric::physics
