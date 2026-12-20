// freeze_soil_mod: freeze_soil (JULES), frozen and unfrozen soil moisture fractions.
#include "jules/freeze_soil.hpp"

#include <cfloat>
#include <limits>
#include <stdexcept>
#include <vector>

#include "support/fortran.hpp"
#include "jules/host/conversions_mod.hpp"
#include "jules/host/water_constants_mod.hpp"

namespace lfric::physics {

void freeze_soil(int npnts, int nshyd, const double* b, const double* dz, const double* sathh, const double* smcl,
                 const double* tsoil, const double* v_sat, double* sthu, double* sthf) {
  using jules_host::water_constants_mod::dpsidt;
  using jules_host::water_constants_mod::rho_water;
  const double zerodegc = jules_host::conversions_mod::zerodegc;
  const std::size_t n2 = std::size_t(npnts) * nshyd;
  const double snan = std::numeric_limits<double>::signaling_NaN();
  std::vector<double> smclf(n2, snan), smclu(n2, snan), smclsat(n2, snan), tsl(n2, snan), work1(n2, snan);
  std::vector<double> tmax(npnts, snan);
  auto ix = [npnts](int i, int n) { return std::size_t(i - 1) + std::size_t(npnts) * (n - 1); };

  const double tiny_0 = DBL_MIN;
  const double small_value = DBL_EPSILON;
  bool l_dz_zero = false;
  for (int n = 1; n <= nshyd; ++n)
    if (dz[n - 1] < tiny_0) l_dz_zero = true;
  if (l_dz_zero) throw std::runtime_error("freeze_soil: Soil layer thickness is too small.");

  for (int n = 1; n <= nshyd; ++n) {
    for (int i = 1; i <= npnts; ++i) {
      smclsat[ix(i, n)] = rho_water * dz[n - 1] * v_sat[i - 1];
      tsl[ix(i, n)] = tsoil[ix(i, n)] - zerodegc;
      if ((v_sat[i - 1] > tiny_0) && (smcl[ix(i, n)] > small_value)) {
        work1[ix(i, n)] = frpow(smcl[ix(i, n)] / smclsat[ix(i, n)], b[i - 1]);
        if (work1[ix(i, n)] > small_value) {
          tmax[i - 1] = -sathh[i - 1] / (dpsidt * work1[ix(i, n)]);
        } else {
          tmax[i - 1] = -273.15;
        }
      } else {
        tmax[i - 1] = -273.15;
      }

      if (tsl[ix(i, n)] >= tmax[i - 1]) {
        smclu[ix(i, n)] = smcl[ix(i, n)];
        smclf[ix(i, n)] = 0.0;
      } else {
        if (v_sat[i - 1] == 0.0) {
          smclu[ix(i, n)] = 0.0;
          smclf[ix(i, n)] = 0.0;
        } else {
          smclu[ix(i, n)] = smclsat[ix(i, n)] * frpow(-dpsidt * tsl[ix(i, n)] / sathh[i - 1], -1.0 / b[i - 1]);
          smclf[ix(i, n)] = smcl[ix(i, n)] - smclu[ix(i, n)];
        }
      }

      if (smclsat[ix(i, n)] > 0.0) {
        sthf[ix(i, n)] = smclf[ix(i, n)] / smclsat[ix(i, n)];
        sthu[ix(i, n)] = smclu[ix(i, n)] / smclsat[ix(i, n)];
      } else {
        sthf[ix(i, n)] = 0.0;
        sthu[ix(i, n)] = 0.0;
      }
    }
  }
}

}  // namespace lfric::physics
