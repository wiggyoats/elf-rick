// qsat_mod (UM), the real64 water-only routines.
#include "physics/um/qsat_mod.hpp"

#include <algorithm>

#include "physics/fortran.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/um/modules/qsat_data_real64_mod.hpp"

namespace lfric::physics {

namespace {
constexpr double zerodegc = 273.15;  // conversions_mod
constexpr double one = 1.0, pconv = 1.0e-8, term1 = 4.5, term2 = 6.0e-4, term3 = 1.1;
}  // namespace

// qsat_wat_mix_real64_1D
void qsat_wat_mix(double* qs, const double* t, const double* p, int npnts) {
  using namespace qsat_data_real64_mod;
  const double repsilon = planet_constants_mod::repsilon;
  for (int i = 0; i < npnts; ++i) {
    double fsubw = one + pconv * p[i] * (term1 + term2 * (t[i] - zerodegc) * (t[i] - zerodegc));
    double tt = t[i];
    if (t[i] < t_low) {
      tt = t_low;
    } else if (t[i] > t_high) {
      tt = t_high;
    }
    double atable = (tt - t_low + delta_t) / delta_t;
    int itable = int(atable);
    atable = atable - double(itable);
    qs[i] = (one - atable) * es_wat[itable] + atable * es_wat[itable + 1];
    qs[i] = qs[i] * fsubw;
    if (p[i] > term3 * qs[i]) {
      qs[i] = (repsilon * qs[i]) / (p[i] - qs[i]);
    } else {
      qs[i] = (repsilon * qs[i]) / ((term3 * qs[i]) - qs[i]);
    }
  }
}

// qsat_wat_real64_1D
void qsat_wat(double* qs, const double* t, const double* p, int npnts) {
  using namespace qsat_data_real64_mod;
  const double repsilon = planet_constants_mod::repsilon;
  const double one_minus_epsilon = 1.0 - repsilon;
  for (int i = 0; i < npnts; ++i) {
    double fsubw = one + pconv * p[i] * (term1 + term2 * (t[i] - zerodegc) * (t[i] - zerodegc));
    double tt = fmax2(t_low, t[i]);
    tt = fmin2(t_high, tt);
    double atable = (tt - t_low + delta_t) / delta_t;
    int itable = int(atable);
    atable = atable - double(itable);
    qs[i] = (one - atable) * es_wat[itable] + atable * es_wat[itable + 1];
    qs[i] = qs[i] * fsubw;
    qs[i] = (repsilon * qs[i]) / (fmax2(p[i], qs[i]) - one_minus_epsilon * qs[i]);
  }
}

// qsat_mix_real64_1D
void qsat_mix(double* qs, const double* t, const double* p, int npnts) {
  using namespace qsat_data_real64_mod;
  const double repsilon = planet_constants_mod::repsilon;
  for (int i = 0; i < npnts; ++i) {
    double fsubw = one + pconv * p[i] * (term1 + term2 * (t[i] - zerodegc) * (t[i] - zerodegc));
    double tt = t[i];
    if (t[i] < t_low) {
      tt = t_low;
    } else if (t[i] > t_high) {
      tt = t_high;
    }
    double atable = (tt - t_low + delta_t) / delta_t;
    int itable = int(atable);
    atable = atable - double(itable);
    qs[i] = (one - atable) * es[itable] + atable * es[itable + 1];
    qs[i] = qs[i] * fsubw;
    if (p[i] > term3 * qs[i]) {
      qs[i] = (repsilon * qs[i]) / (p[i] - qs[i]);
    } else {
      qs[i] = (repsilon * qs[i]) / ((term3 * qs[i]) - qs[i]);
    }
  }
}

}  // namespace lfric::physics
