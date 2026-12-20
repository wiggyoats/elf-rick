// dewpnt (JULES science/surface/dewpnt_jls.f90).
#include "jules/dewpnt_jls.hpp"

#include <cmath>
#include <vector>

#include "jules/host/planet_constants_mod.hpp"
#include "jules/host/water_constants_mod.hpp"
#include "jules/host/qsat_mod.hpp"

namespace lfric::physics {

// dewpnt_mod: dewpnt
void dewpnt(const double* q, const double* p, const double* t, int p_field, double* td) {
  const double rl1 = -2.73e3;
  const double lc = jules_host::water_constants_mod::lc, tm = jules_host::water_constants_mod::tm;
  const double repsilon = jules_host::planet_constants_mod::repsilon, rv = jules_host::planet_constants_mod::rv;
  std::vector<double> p1(p_field), rl(p_field), q0(p_field), v_pres(p_field);
  for (int i = 0; i < p_field; ++i) {
    p1[i] = p[i] / 100.0;
    rl[i] = lc + rl1 * (t[i] - tm);
    v_pres[i] = q[i] * p1[i] / (repsilon + q[i]);
  }
  qsat_wat(q0.data(), t, p, p_field);
  for (int i = 0; i < p_field; ++i) {
    if (v_pres[i] > 0.0) {
      const double es0 = (q0[i] * p1[i]) / (repsilon + q0[i]);
      const double rt = (1 / t[i]) - (rv * std::log(v_pres[i] / es0)) / rl[i];
      td[i] = 1.0 / rt;
      if (td[i] > t[i]) td[i] = t[i];
    } else {
      td[i] = 0.0;
    }
  }
}

}  // namespace lfric::physics
