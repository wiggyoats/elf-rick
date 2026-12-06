// m3_incs (m3_incs.f90)
#include "physics/casim/m3_incs.hpp"

#include <cstdio>
#include <limits>

#include "physics/casim/lookup.hpp"

namespace lfric::physics::casim {

// m3_inc_type4 (m3_incs.f90)
void m3_inc_type4(double dm3_y, double c_x, double c_y, double p3, double& dm3_x) {
  dm3_x = (-frpow(c_y / c_x, p3 / 3.0)) * dm3_y;
}

// m3_inc_type3 (m3_incs.f90)
void m3_inc_type3(double p1, double p2, double p3, double dm1, double dm2, double& dm3, double mu) {
  double k1 = uninit_value<double>(), k2 = uninit_value<double>(), k3 = uninit_value<double>();

  k3 = p2 - p1;
  k1 = (p3 - p2) / k3;
  k2 = (p1 - p3) / k3;

  dm3 = (gfunc(mu, p1, p2, p3) * frpow(dm1, -k1)) * frpow(dm2, -k2);
}

// Fortran SPACING for a positive real
static inline double spacing_pos(double x) {
  x = std::fabs(x);
  return std::nextafter(x, std::numeric_limits<double>::infinity()) - x;
}

// m3_inc_type2 (m3_incs.f90)
void m3_inc_type2(double m1, double m2, double m3, double p1, double p2, double p3, double dm1, double dm2,
                  double& dm3, const double* mu_init) {
  double k1 = uninit_value<double>(), k2 = uninit_value<double>(), k3 = uninit_value<double>();
  double fac = uninit_value<double>();

  if (m1 > 0.0) {
    k1 = p3 - p2;
    k2 = p1 - p3;
    k3 = p2 - p1;

    if (std::fabs(p3 - 6.0) < spacing_pos(p3)) {  // p3=6
      fac = ((((m1 + dm1) / m1) * ((m1 + dm1) / m1)) * (m2 / (m2 + dm2))) - 1.0;
    } else if (std::fabs(p3 - 4.5) < spacing_pos(p3)) {  // p3=4.5
      fac = std::sqrt(((((m1 + dm1) / m1) * ((m1 + dm1) / m1)) * ((m1 + dm1) / m1)) * (m2 / (m2 + dm2))) - 1.0;
    } else if (std::fabs(p3 - 1.5) < spacing_pos(p3)) {  // p3=1.5
      fac = std::sqrt(((m1 + dm1) / m1) * ((m2 + dm2) / m2)) - 1.0;
    } else {
      fac = std::exp((k1 * std::log(m1 / (m1 + dm1)) + k2 * std::log(m2 / (m2 + dm2))) / k3) - 1.0;
    }
    if (fac < -1.0) {
      // throw_mphys_error(warn, ...): a warning only, execution continues
      std::fprintf(stderr, "m3_incs:M3_INC_TYPE2: m3inc_2 ERROR: %g %g %g %g %g %g %g %g %g\n", fac, m1, m2, m3,
                   dm1, dm2, k1, k2, k3);
    }
    dm3 = m3 * fac;
  } else {  // If there is no pre-existing mass, then use type 3
    m3_inc_type3(p1, p2, p3, dm1, dm2, dm3, mu_init ? *mu_init : uninit_value<double>());
  }
}

// m3_inc_type1 (m3_incs.f90)
void m3_inc_type1(double m1, double m2, double dm1, double& dm2) {
  dm2 = (dm1 * m1) / m2;
}

}  // namespace lfric::physics::casim
