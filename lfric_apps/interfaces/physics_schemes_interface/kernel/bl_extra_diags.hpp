#pragma once
#include <cstdint>

namespace lfric::physics {

// The fields of bl_extra_diags_kernel_mod's argument list. The diagnostics that were not requested are the Fortran's
// empty_real_data pointers: nullptr here.
struct BlExtraDiagsArgs {
  const double *rho_in_w3, *wetrho_in_w3, *heat_flux_bl, *moist_flux_bl, *exner_in_wth, *mci, *mr, *nr_mphys, *ns_mphys, *murk,
      *acc_ins_du, *cor_ins_du, *zh, *t1p5m, *q1p5m, *qcl1p5m, *t1p5m_ssi, *q1p5m_ssi, *qcl1p5m_ssi, *t1p5m_land, *q1p5m_land,
      *qcl1p5m_land, *wspd10m, *z0m_eff, *bl_weight_1dbl, *ls_rain_2d, *ls_snow_2d, *lsca_2d, *conv_rain_2d, *conv_snow_2d,
      *cca_2d_in, *ustar_implicit;
  double *thermal_speed, *wind_gust, *scale_dep_wind_gust, *fog_fraction, *fog_fraction_ssi, *fog_fraction_land, *vis_prob_5km,
      *dew_point, *dew_point_ssi, *dew_point_land, *visibility_with_precip, *visibility_no_precip, *vis_with_precip_land,
      *vis_with_precip_ssi, *visibility_with_dust, *visibility_with_precip_dust;
  // the namelist and module values the kernel reads (aerosol murk_visibility, blayer c_gust, planet cp, gravity, p_zero, kappa)
  bool murk_visibility, microphysics_casim;
  double c_gust, cp, gravity, p_zero, kappa;
};

// bl_extra_diags_kernel_mod: bl_extra_diags_code for one column (the map arguments are the cell's, 1-based).
void bl_extra_diags_code(int32_t nlayers, const BlExtraDiagsArgs& a, const int32_t* map_w3, const int32_t* map_wth,
                         const int32_t* map_2d);

}  // namespace lfric::physics
