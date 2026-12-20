// bm_ql_mean (UM large_scale_cloud/bm_ql_mean.f90), ported bit for bit.
#include "science/physics_schemes/um/bm_ql_mean.hpp"

#include <cstddef>

namespace lfric::physics {

void bm_ql_mean(int row_length, int nlevels, const double* qt_in, const double* p_theta_levels, double* ql_mean) {
  auto ix = [row_length](int i, int k) { return std::size_t(i - 1) + std::size_t(row_length) * (k - 1); };

  for (int i = 1; i <= row_length; ++i) ql_mean[ix(i, 1)] = 0.0;

  for (int k = 2; k <= nlevels; ++k) {
    for (int i = 1; i <= row_length; ++i) {
      ql_mean[ix(i, k)] = ql_mean[ix(i, k - 1)] + 0.5 * (qt_in[ix(i, k - 1)] + qt_in[ix(i, k)]) *
                                                      (p_theta_levels[ix(i, k - 1)] - p_theta_levels[ix(i, k)]);
    }
  }

  for (int k = 2; k <= nlevels; ++k) {
    for (int i = 1; i <= row_length; ++i) {
      ql_mean[ix(i, k)] = ql_mean[ix(i, k)] / (p_theta_levels[ix(i, 1)] - p_theta_levels[ix(i, k)]);
    }
  }

  for (int i = 1; i <= row_length; ++i) ql_mean[ix(i, 1)] = qt_in[ix(i, 1)];
}

}  // namespace lfric::physics
