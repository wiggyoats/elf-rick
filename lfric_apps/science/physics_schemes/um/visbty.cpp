// visbty (UM atmosphere_service/visbty.f90) and vistoqt (atmosphere_service/vistoqt.f90).
#include "science/physics_schemes/um/visbty.hpp"

#include <cmath>
#include <stdexcept>
#include <vector>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/modules/conversions_mod.hpp"
#include "science/physics_schemes/um/modules/visbty_constants_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics {

using namespace visbty_constants_mod;

// visbty_mod: visbty
void visbty(const double* p_layer, const double* t, const double* q, const double* qcl, const double* aerosol, double prob,
            double rhcrit, bool l_murk, int p_field, double* visibility) {
  const double pi = conversions_mod::pi;
  const double rho_water = water_constants_mod::rho_water;
  const double rhmax = 0.99, rhmin = 0.001, weight = 0.75, delta_radius_star = 0.001, qt_limit = 0.0001;
  const double radius_star_min = 1.0, radius_star_max = 1000.0, radius_star_factor = 4.0;
  const int niterations = 20;
  std::vector<double> qt(p_field), qs(p_field);
  double n = 0.0, m_over_m0 = 0.0, radius_dry = 0.0, a = 0.0, radius_act = 0.0, radius_star_act = 0.0, qt_mod_factor = 0.0;

  if (prob == 0.5) {
    qt_mod_factor = 0.0;
  } else if (prob >= 0.0 && prob < 0.5) {
    qt_mod_factor = (1.0 - std::sqrt(2.0 * prob));
  } else if (prob >= 0.5 && prob <= 1.0) {
    qt_mod_factor = -(1.0 - std::sqrt(2.0 * (1.0 - prob)));
  }
  for (int point = 0; point < p_field; ++point) qt[point] = q[point] + qcl[point];
  qsat_wat(qs.data(), t, p_layer, p_field);

  if (!l_murk) {
    m_over_m0 = fmax2(10.0 / m0 * 1.0e-9, 0.0001);
    n = n0 * frpow(m_over_m0, 1.0 - 3 * power);
    radius_dry = radius0 * frpow(m_over_m0, power);
    a = a0 / radius_dry;
    radius_act = std::sqrt((3 * b0 * fipow(radius_dry, 3)) / a0);
    radius_star_act = radius_act / radius_dry;
  }
  for (int point = 0; point < p_field; ++point) {
    if (l_murk) {
      m_over_m0 = fmax2(fmax2(aerosol[point] / m0 * 1.0e-9, aero0 / m0 * 1.0e-9), 0.0001);
      n = n0 * frpow(m_over_m0, 1.0 - 3 * power);
      radius_dry = radius0 * frpow(m_over_m0, power);
      a = a0 / radius_dry;
      radius_act = std::sqrt((3 * b0 * fipow(radius_dry, 3)) / a0);
      radius_star_act = radius_act / radius_dry;
    }
    const double bs = (1.0 - rhcrit) * qs[point];
    const double qt_mod = fmax2(qt_limit, qt[point] + qt_mod_factor * bs);
    const double rh_lim = fmin2(fmax2(qt_mod / qs[point], rhmin), rhmax);
    double radius_star2 = frpow(1.0 - b0 / std::log(rh_lim), onethird);
    int iteration = 0;
    double radius_star_diff = 1.0;
    double radius_star1 = radius_star2;
    while (iteration < niterations && radius_star_diff > delta_radius_star) {
      iteration = iteration + 1;
      radius_star1 = weight * radius_star2 + (1.0 - weight) * radius_star1;
      double rhterm, rhderiv;
      if (radius_star1 < radius_star_act) {
        rhterm = std::exp(a / radius_star1 - b0 / (fipow(radius_star1, 3) - 1.0)) * qs[point];
        rhderiv = -rhterm * (-a / (fipow(radius_star1, 2)) +
                             (3.0 * b0 * fipow(radius_star1, 2)) / fipow(fipow(radius_star1, 3) - 1.0, 2));
      } else {
        rhterm = std::exp(a / radius_star_act - b0 / (fipow(radius_star_act, 3) - 1.0)) * qs[point];
        rhderiv = 0.0;
      }
      const double qlterm = n * fourthirds * pi * rho_water * fipow(radius_dry, 3) * (fipow(radius_star1, 3) - 1.0);
      const double qlderiv = -n * 4.0 * pi * rho_water * fipow(radius_dry, 3) * fipow(radius_star1, 2);
      const double fn = qt_mod - rhterm - qlterm;
      const double deriv = rhderiv + qlderiv;
      radius_star2 = radius_star1 - fn / deriv;
      if (radius_star2 < radius_star_min) radius_star2 = radius_star_min;
      if (radius_star2 > radius_star_max) radius_star2 = radius_star_max;
      if (radius_star2 > radius_star_factor * radius_star1) radius_star2 = radius_star_factor * radius_star1;
      if (radius_star2 < radius_star1 / radius_star_factor) radius_star2 = radius_star1 / radius_star_factor;
      radius_star_diff = std::fabs(radius_star1 - radius_star2);
    }
    const double radius = radius_star2 * radius_dry;
    const double recipvis = (n * fipow(radius, 2)) / visfactor + recipvisair;
    visibility[point] = 1 / recipvis;
  }
}

// vistoqt_mod: vistoqt
void vistoqt(const double* visibility, const double* qs, const double* aerosol, bool l_murk, int npoints, double* qt) {
  const double pi = conversions_mod::pi;
  const double rho_water = water_constants_mod::rho_water;
  const double qt_limit = 0.0001;
  double n = 0.0, m_over_m0 = 0.0, radius_dry = 0.0, a = 0.0, radius_act = 0.0, radius_star_act = 0.0;
  if (!l_murk) {
    m_over_m0 = fmax2(10.0 / m0 * 1.0e-9, 0.0001);
    n = n0 * frpow(m_over_m0, 1.0 - 3 * power);
    radius_dry = radius0 * frpow(m_over_m0, power);
    a = a0 / radius_dry;
    radius_act = std::sqrt((3 * b0 * fipow(radius_dry, 3)) / a0);
    radius_star_act = radius_act / radius_dry;
  }
  for (int point = 0; point < npoints; ++point) {
    if (l_murk) {
      m_over_m0 = fmax2(fmax2(aerosol[point] / m0 * 1.0e-9, aero0 / m0 * 1.0e-9), 0.0001);
      n = n0 * frpow(m_over_m0, 1.0 - 3 * power);
      radius_dry = radius0 * frpow(m_over_m0, power);
      a = a0 / radius_dry;
      radius_act = std::sqrt((3 * b0 * fipow(radius_dry, 3)) / a0);
      radius_star_act = radius_act / radius_dry;
    }
    double radius = (visfactor / n) * (1.0 / visibility[point] - recipvisair);
    if (radius > 0.0) {
      radius = std::sqrt(radius);
    } else {
      radius = radius_dry;
    }
    if (radius > radius_dry) {
      const double radius_star = radius / radius_dry;
      const double ql = fourthirds * pi * rho_water * n * (fipow(radius, 3) - fipow(radius_dry, 3));
      double rh;
      if (radius_star < radius_star_act) {
        rh = std::exp(a / radius_star - b0 / (fipow(radius_star, 3) - 1.0));
      } else {
        rh = std::exp(a / radius_star_act - b0 / (fipow(radius_star_act, 3) - 1.0));
      }
      qt[point] = fmax2(rh * qs[point] + ql, qt_limit);
    } else {
      qt[point] = qt_limit;
    }
  }
}

}  // namespace lfric::physics
