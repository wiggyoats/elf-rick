// module qsat_funs (qsat_casim_func.f90)
#pragma once

#include "physics/casim/casim_common.hpp"

namespace lfric::physics::casim {

double qsaturation(double T, double p);
double qisaturation(double T, double p);
double dqwsatdt(double qsat, double T);
inline double Qsaturation(double T, double p) { return qsaturation(T, p); }
inline double Qisaturation(double T, double p) { return qisaturation(T, p); }

}  // namespace lfric::physics::casim
