// module qsat_funs (qsat_casim_func.f90)
#include "physics/casim/qsat_casim_func.hpp"

namespace lfric::physics::casim {

// Qsaturation (qsat_casim_func.f90): saturation mixing ratio over water (T in K, p in mb)
double qsaturation(double T, double p) {
  const double tk0c = 273.15, qsa1 = 3.8, qsa2 = -17.2693882, qsa3 = 35.86, qsa4 = 6.109;
  if (T > qsa3 && p * std::exp(qsa2 * (T - tk0c) / (T - qsa3)) > qsa4) {
    return qsa1 / (p * std::exp(qsa2 * (T - tk0c) / (T - qsa3)) - qsa4);
  }
  return 999.0;
}

// Qisaturation (qsat_casim_func.f90): saturation mixing ratio over ice
double qisaturation(double T, double p) {
  const double tk0c = 273.15, qis1 = 3.8, qis2 = -21.8745584, qis3 = 7.66, qis4 = 6.109;
  if (T > qis3 && p * std::exp(qis2 * (T - tk0c) / (T - qis3)) > qis4) {
    return qis1 / (p * std::exp(qis2 * (T - tk0c) / (T - qis3)) - qis4);
  }
  return 999.0;
}

// dqwsatdt (qsat_casim_func.f90)
double dqwsatdt(double qsat, double T) {
  const double tk0c = 273.15, qsa1 = 3.8, qsa2 = -17.2693882, qsa3 = 35.86, qsa4 = 6.109;
  return -qsa2 * (tk0c - qsa3) * (1.0 + qsa4 * qsat / qsa1) * qsat * frpow(T - qsa3, -2.0);
}

}  // namespace lfric::physics::casim
