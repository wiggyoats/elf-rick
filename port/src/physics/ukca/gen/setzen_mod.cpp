// setzen_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/setzen_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/photol_constants_mod.hpp"
#include "physics/ukca/modules/ukca_parpho_mod.hpp"

namespace lfric::physics::uk {

// setzen (setzen_mod.f90 lines 48-143)
void setzen(double* tabang_p, double* zenmax_p, double* altc_p, double* tabt_p, double* tabo3_p) {
  const auto& pi = photol_constants_mod::const_pi;
  const auto& planet_radius = photol_constants_mod::const_planet_radius;
  using ukca_parpho_mod::jplev;
  using ukca_parpho_mod::jpchi;
  using ukca_parpho_mod::jps90;
  using ukca_parpho_mod::jpchin;
  using ukca_parpho_mod::jptem;
  using ukca_parpho_mod::jpo3p;
  using ukca_parpho_mod::szamax;
  using ukca_parpho_mod::tmin;
  using ukca_parpho_mod::tmax;
  using ukca_parpho_mod::o3min;
  using ukca_parpho_mod::o3max;
  V1<double> tabang{tabang_p, 1};
  V1<double> zenmax{zenmax_p, 1};
  V1<double> altc{altc_p, 1};
  V1<double> tabt{tabt_p, 1};
  V1<double> tabo3{tabo3_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "SETZEN";
  [[maybe_unused]] double re = uninit_value<double>();
  [[maybe_unused]] double cosint = uninit_value<double>();
  [[maybe_unused]] double radint = uninit_value<double>();
  [[maybe_unused]] double tdif = uninit_value<double>();
  [[maybe_unused]] double o3dif = uninit_value<double>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int jc = uninit_value<int>();
  [[maybe_unused]] int jt = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  cosint = (1.0 / static_cast<double>(((jpchi - 1) - jps90)));
  radint = ((((szamax - 90.0)) * pi) / ((180.0 * static_cast<double>(jps90))));
  tabang(1) = 0.0;
  { const int _e1 = (jpchin - 1);
  for (j = 2; j <= _e1; ++j) {
    jc = std::abs((j - jpchin));
    tabang(j) = std::acos((cosint * static_cast<double>(jc)));
  } }
  tabang(jpchin) = (0.5 * pi);
  { const int _e2 = jpchi;
  for (j = (jpchin + 1); j <= _e2; ++j) {
    tabang(j) = ((0.5 * pi) + (static_cast<double>((j - jpchin)) * radint));
  } }
  re = (planet_radius / 1.0e3);
  { const int _e3 = jplev;
  for (j = 1; j <= _e3; ++j) {
    zenmax(j) = ((pi - std::asin((re / ((re + altc(j)))))));
  } }
  if ((jptem == 1)) {
    tabt(1) = (0.5 * ((tmin + tmax)));
  } else {
    tabt(1) = tmin;
    tabt(jptem) = tmax;
    tdif = (((tmax - tmin)) / static_cast<double>((jptem - 1)));
    { const int _e4 = (jptem - 1);
    for (jt = 2; jt <= _e4; ++jt) {
      tabt(jt) = (tmin + (tdif * static_cast<double>((jt - 1))));
    } }
  }
  if ((jpo3p == 1)) {
    tabo3(1) = 1.0;
  } else {
    tabo3(1) = o3min;
    tabo3(jpo3p) = o3max;
    o3dif = (((o3max - o3min)) / static_cast<double>((jpo3p - 1)));
    { const int _e5 = (jpo3p - 1);
    for (jt = 2; jt <= _e5; ++jt) {
      tabo3(jt) = (o3min + (o3dif * static_cast<double>((jt - 1))));
    } }
  }
  return;
}

}  // namespace lfric::physics::uk
