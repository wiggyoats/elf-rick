// Diagnostic kernels of physics_schemes_interface on pressure levels, by hand, for one column and one level: pres_interp_kernel_mod,
// heaviside_kernel_mod, temp_on_pres_kernel_mod, geo_on_pres_kernel_mod and level_interp_mdi_kernel_mod; and
// aviation_thickness_snow_kernel_mod. A column is `ndata` values upwards from its lowest: the layers of a W3 field (top_df + 1 = nlayers) or the
// nlayers + 1 levels of a Wtheta one. desired_ex is the level's exner pressure, (plev / p_zero)**kappa.
#pragma once
#include <cmath>
#include <vector>

#include "interfaces/physics_schemes_interface/kernel/column_diags.hpp"

namespace lfric::physics {

// The first point whose exner is below the level's: -1 when the level is above the model's top, 0 when it is under the lowest point
inline int level_above_pressure(const int ndata, const double* ex_at_data, const double desired_ex) {
  for (int k = 0; k < ndata; ++k)
    if (ex_at_data[k] < desired_ex) return k;
  return -1;
}

// The interpolation the three kernels share, linear in exner between level_above - 1 and level_above
inline double between_levels(const double* data, const double* ex, const int level_above, const double desired_ex) {
  return ((desired_ex - ex[level_above - 1]) * data[level_above] - (desired_ex - ex[level_above]) * data[level_above - 1]) /
         (ex[level_above] - ex[level_above - 1]);
}

// pres_interp_code: the end values are kept outside the model
inline double pres_interp(const int ndata, const double* data, const double* ex_at_data, const double desired_ex) {
  const int level_above = level_above_pressure(ndata, ex_at_data, desired_ex);
  if (level_above == -1) return data[ndata - 1];
  if (level_above == 0) return data[0];
  return between_levels(data, ex_at_data, level_above, desired_ex);
}

// heaviside_code: whether a level is outside the model, where the kernel sets the field to zero
inline bool outside_model(const int nlayers, const double* exner_wth, const double desired_ex) {
  return exner_wth[0] < desired_ex || exner_wth[nlayers] > desired_ex;
}

// The last level no more than extrap_height above the surface. (The Fortran leaves it unset in a model that is no deeper than that.)
inline int extrapolation_level(const int nlayers, const double* height_wth, const double extrap_height) {
  for (int k = 1; k <= nlayers; ++k)
    if (height_wth[k] - height_wth[0] > extrap_height) return k - 1;
  return nlayers;
}

// temp_on_pres_code: below the surface, the temperature about 200 m up along a fixed lapse rate
inline double temp_on_pres(const int nlayers, const double* temp, const double* exner_wth, const double* height_wth, const double desired_ex,
                           const double ex_power) {
  const int level_above = level_above_pressure(nlayers + 1, exner_wth, desired_ex);
  if (level_above == -1) return temp[nlayers];
  if (level_above == 0) {
    const int level_extrap = extrapolation_level(nlayers, height_wth, 200.0);
    return temp[level_extrap] * std::pow(desired_ex / exner_wth[level_extrap], ex_power);
  }
  return between_levels(temp, exner_wth, level_above, desired_ex);
}

// geo_on_pres_code: the geopotential height from the geopotential in the layers (W3). Above the model by the hydrostatic equation, below the lowest layer
// along the fixed lapse rate between that layer and a level about 2000 m up.
inline double geo_on_pres(const int nlayers, const double* geopotential, const double* exner_w3, const double* theta, const double* height_wth,
                          const double* exner_wth, const double desired_ex, const double cp, const double gravity, const double planet_radius,
                          const double ex_power, const bool shallow) {
  const int top_df = nlayers - 1, level_above = level_above_pressure(nlayers, exner_w3, desired_ex);
  if (level_above == -1) return (geopotential[top_df] - (desired_ex - exner_w3[top_df]) * cp * theta[nlayers]) / gravity;
  if (level_above == 0) {
    const int level_extrap = extrapolation_level(nlayers, height_wth, 2000.0);
    const double geo_ht_extrap = shallow ? height_wth[level_extrap] : height_wth[level_extrap] / (1.0 + height_wth[level_extrap] / planet_radius);
    const double geo_ht_lowest = geopotential[0] / gravity;
    const double h_ref_lev = (geo_ht_extrap - geo_ht_lowest) / (1.0 - std::pow(exner_wth[level_extrap] / exner_w3[0], ex_power));
    return geo_ht_lowest + h_ref_lev * (1.0 - std::pow(desired_ex / exner_w3[0], ex_power));
  }
  return between_levels(geopotential, exner_w3, level_above, desired_ex) / gravity;
}

// aviation_thickness_snow_kernel_code's probability of snow [%], from the geopotential heights of the 1000 and 850 hPa levels
inline double snow_probability(const double gph_1000, const double gph_850) {
  double p = 5220.0 + 3.86666 * gph_1000 - 4.0 * gph_850;
  if (gph_1000 > 1.0e8) p = 0.0;
  if (p < 0.0)
    p = 0.0;
  else if (p > 100.0)
    p = 100.0;
  return p;
}

// level_interp_mdi_code: the data where the coordinate, which need not be monotonic, last passes the target on the way up; cubic (Lagrange) inside the
// column if asked for, linear at its ends, missing outside
inline double level_interp_mdi(const int ndata, const double* data, const double* coord, const double target_lev, const bool cubic) {
  const int top_df = ndata - 1;
  int below = -1;
  if (target_lev <= coord[top_df])
    for (int k = 0; k <= top_df - 1; ++k)
      if (coord[k] <= target_lev) below = k;
  if (below == -1) return diag_rmdi;
  if (!cubic || below == 0 || below == top_df - 1)
    return ((target_lev - coord[below]) * data[below + 1] - (target_lev - coord[below + 1]) * data[below]) / (coord[below + 1] - coord[below]);
  const double c_minus = coord[below - 1], c_here = coord[below], c_plus = coord[below + 1], c_plus2 = coord[below + 2];
  return ((target_lev - c_here) * (target_lev - c_plus) * (target_lev - c_plus2)) / ((c_minus - c_here) * (c_minus - c_plus) * (c_minus - c_plus2)) *
             data[below - 1] +
         ((target_lev - c_minus) * (target_lev - c_plus) * (target_lev - c_plus2)) / ((c_here - c_minus) * (c_here - c_plus) * (c_here - c_plus2)) *
             data[below] +
         ((target_lev - c_minus) * (target_lev - c_here) * (target_lev - c_plus2)) / ((c_plus - c_minus) * (c_plus - c_here) * (c_plus - c_plus2)) *
             data[below + 1] +
         ((target_lev - c_minus) * (target_lev - c_here) * (target_lev - c_plus)) / ((c_plus2 - c_minus) * (c_plus2 - c_here) * (c_plus2 - c_plus)) *
             data[below + 2];
}

}  // namespace lfric::physics
