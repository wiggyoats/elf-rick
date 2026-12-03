// jules_land_sf_explicit (JULES jules/science/surface/jules_land_sf_explicit_jls.f90), land_pts = 0.
#include "physics/jules/jules_land_sf_explicit_jls.hpp"

#include <stdexcept>

#include "physics/jules/modules/jules_science_fixes_mod.hpp"
#include "physics/jules/modules/jules_snow_mod.hpp"
#include "physics/jules/modules/theta_field_sizes_mod.hpp"

namespace lfric::physics {

bool jules_land_sf_explicit(int land_pts, strnewsfdiag& sf_diag, V2<double> rhokm_land, V2<double> cd_land,
                            V2<double> ch_land) {
  const int t_i_length = theta_field_sizes::t_i_length;
  const int t_j_length = theta_field_sizes::t_j_length;
  if (land_pts > 0) throw std::runtime_error("jules_land_sf_explicit: land points not ported");
  if (sf_diag.l_tau_1 || sf_diag.l_tau_surft || sf_diag.l_ra || sf_diag.su10 || sf_diag.sv10 || sf_diag.st1p5 ||
      sf_diag.sq1p5 || sf_diag.l_et_stom || sf_diag.l_et_stom_surft)
    throw std::runtime_error("jules_land_sf_explicit: land diagnostics not ported");

  for (int j = 1; j <= t_j_length; ++j)
    for (int i = 1; i <= t_i_length; ++i) {
      rhokm_land(i, j) = 0.0;
      cd_land(i, j) = 0.0;
      ch_land(i, j) = 0.0;
    }

  // Everything else on the land tiles loops over land points or over surft_pts(n) = 0 (tilepts).
  // The sfl_int / stdev1 calls for each tile have no points, so they change nothing.

  // l_fix_wind_snow: snow-unloading tiles make cdr10m (the 10 m exchange) a requested diagnostic
  bool l_cdr10m_snow = false;
  if (jules_science_fixes_mod::l_fix_wind_snow) {
    const auto& cansnowtile = jules_snow_mod::cansnowtile;
    const auto& unload_rate_u = jules_snow_mod::unload_rate_u;
    for (std::size_t n = 0; n < cansnowtile.size() && n < unload_rate_u.size(); ++n)
      if (cansnowtile[n] && unload_rate_u[n] != 0.0) l_cdr10m_snow = true;
  }

  if (sf_diag.suv10m_n) {
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i) {
        sf_diag.cdr10m_n(i, j) = 0.0;
        sf_diag.cd10m_n(i, j) = 0.0;
      }
  }
  return l_cdr10m_snow;
}

}  // namespace lfric::physics
