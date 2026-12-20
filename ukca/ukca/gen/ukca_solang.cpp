// ukca_solang (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_solang.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"

namespace lfric::physics::uk {

// ukca_solang (ukca_solang.f90 lines 48-107)
void ukca_solang(double sindec, double t, double dt, double eqt, double* sinlat_p, double* coslat_p, double* longit_p, int k, double* cosz_p) {
  using ukca_constants::rsec_per_day;
  using ukca_constants::pi;
  using ukca_constants::pi_over_180;
  V1<double> sinlat{sinlat_p, 1};
  V1<double> coslat{coslat_p, 1};
  V1<double> longit{longit_p, 1};
  V1<double> cosz{cosz_p, 1};
  const double s2r = ((2.0 * pi) / rsec_per_day);
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_SOLANG";
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] double sinsin = uninit_value<double>();
  [[maybe_unused]] double coscos = uninit_value<double>();
  [[maybe_unused]] double hat = uninit_value<double>();
  [[maybe_unused]] double difsin = uninit_value<double>();
  [[maybe_unused]] double trad = uninit_value<double>();
  [[maybe_unused]] double dtrad = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  [[maybe_unused]] double cosdec = uninit_value<double>();
  trad = ((t * s2r) - pi);
  dtrad = (dt * s2r);
  cosdec = std::sqrt((1.0 - fipow(sindec, 2)));
  { const int _e1 = k;
  for (j = 1; j <= _e1; ++j) {
    sinsin = (sindec * sinlat(j));
    coscos = (cosdec * coslat(j));
    hat = (((pi_over_180 * longit(j)) + trad) + eqt);
    difsin = (std::sin((hat + dtrad)) - std::sin(hat));
    cosz(j) = (((difsin * coscos) / dtrad) + sinsin);
  } }
  return;
}

}  // namespace lfric::physics::uk
