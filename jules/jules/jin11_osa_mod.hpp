#pragma once

namespace lfric::physics {

// Jin11_osa_mod: Jin11_osa (open-sea albedo; osa(nd_points, 2, nd_bands) column-major).
void Jin11_osa(int nd_bands, const double* band_bot, const double* band_top, int nd_points, const double* cosz_in,
               const double* ws_10m_in, const double* chloro_in, double* osa);

}  // namespace lfric::physics
