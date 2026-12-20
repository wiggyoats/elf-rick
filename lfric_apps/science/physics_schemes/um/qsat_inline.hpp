// The double-precision water saturation mixing ratios of qsat_mod for one point, callable from host and device code.
// The tables are passed in (the tables in qsat_data_real64_mod are host constants a device kernel cannot index);
// qsat_mod.cpp's loops call these, so the host and the device run the same arithmetic.
#pragma once

#include <Kokkos_Core.hpp>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/modules/qsat_data_real64_mod.hpp"

namespace lfric::physics {

namespace qsat_inline_detail {
inline constexpr double zerodegc = 273.15;  // conversions_mod
inline constexpr double one = 1.0, pconv = 1.0e-8, term1 = 4.5, term2 = 6.0e-4, term3 = 1.1;
}  // namespace qsat_inline_detail

// qsat_wat_mix_real64_1D at one point; es_wat is qsat_data_real64_mod::es_wat (or a copy in device memory).
KOKKOS_INLINE_FUNCTION double qsat_wat_mix_point(const double t, const double p, const double* es_wat, const double repsilon) {
  using namespace qsat_data_real64_mod;
  using namespace qsat_inline_detail;
  double fsubw = one + pconv * p * (term1 + term2 * (t - zerodegc) * (t - zerodegc));
  double tt = t;
  if (t < t_low) {
    tt = t_low;
  } else if (t > t_high) {
    tt = t_high;
  }
  double atable = (tt - t_low + delta_t) / delta_t;
  int itable = int(atable);
  atable = atable - double(itable);
  double qs = (one - atable) * es_wat[itable] + atable * es_wat[itable + 1];
  qs = qs * fsubw;
  if (p > term3 * qs) {
    qs = (repsilon * qs) / (p - qs);
  } else {
    qs = (repsilon * qs) / ((term3 * qs) - qs);
  }
  return qs;
}

// qsat_wat_real64_1D at one point.
KOKKOS_INLINE_FUNCTION double qsat_wat_point(const double t, const double p, const double* es_wat, const double repsilon) {
  using namespace qsat_data_real64_mod;
  using namespace qsat_inline_detail;
  const double one_minus_epsilon = 1.0 - repsilon;
  double fsubw = one + pconv * p * (term1 + term2 * (t - zerodegc) * (t - zerodegc));
  double tt = fmax2(t_low, t);
  tt = fmin2(t_high, tt);
  double atable = (tt - t_low + delta_t) / delta_t;
  int itable = int(atable);
  atable = atable - double(itable);
  double qs = (one - atable) * es_wat[itable] + atable * es_wat[itable + 1];
  qs = qs * fsubw;
  qs = (repsilon * qs) / (fmax2(p, qs) - one_minus_epsilon * qs);
  return qs;
}

}  // namespace lfric::physics
