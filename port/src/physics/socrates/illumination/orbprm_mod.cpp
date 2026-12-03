// orbprm_mod (SOCRATES illumination).
#include "physics/socrates/illumination/orbprm_mod.hpp"

#include <stdexcept>

#include "infrastructure/constants.hpp"

namespace lfric::physics::socrates {

void orbprm(int day, int /*year*/, bool l_sec_var, bool lcal360, double& e, double& gamph, double& oblq,
            double& mean_anomaly) {
  // astro_constants_mod defaults
  const double pi = PI;
  const double e_dflt = 1.6710222E-02;
  const double lph_dflt = 102.94719 * pi / 180.0;
  const double oblq_dflt = 0.409092804;
  const double tau0_dflt = 2.667;
  const double tropyearlength = 365.2424;
  const double twopi = 2.0 * pi;

  if (l_sec_var) throw std::runtime_error("orbprm: secular variation of the orbit not ported");
  if (lcal360) throw std::runtime_error("orbprm: 360-day calendar not ported");

  double tau0;
  e = e_dflt;
  oblq = oblq_dflt;
  gamph = pi - lph_dflt;
  tau0 = tau0_dflt;

  mean_anomaly = (twopi / tropyearlength) * (double(day) - tau0 - 0.5);
}

}  // namespace lfric::physics::socrates
