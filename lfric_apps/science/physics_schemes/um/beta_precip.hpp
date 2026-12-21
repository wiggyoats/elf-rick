// beta_precip (UM large_scale_precipitation/beta_precip-btprec3c.f90): the extinction coefficients of rain and snow.
#pragma once

namespace lfric::physics {

// beta_precip_mod: beta_precip. With CASIM (l_casim) the large-scale rain and snow extinction come from the rain mass qrain, the snow
// mass qcf and the rain and snow numbers (single values of the point: the Fortran's rainnumber and snownumber at level 1).
// The arrays have p_field points; the points k1stpt .. k1stpt+points-1 (1-based) are set.
void beta_precip(const double* ls_rain, const double* ls_snow, const double* c_rain, const double* c_snow, const double* qcf,
                 const double* rho, const double* t, const double* pressure, const double* lca, const double* cca, bool pct, bool avg,
                 int p_field, int points, int k1stpt, double* beta_ls_rain, double* beta_ls_snow, double* beta_c_rain,
                 double* beta_c_snow, const double* qrain = nullptr, const double* rain_num = nullptr,
                 const double* snow_num = nullptr);

}  // namespace lfric::physics
