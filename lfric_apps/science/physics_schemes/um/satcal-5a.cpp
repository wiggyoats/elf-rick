// satcal-5a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/satcal-5a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"

namespace lfric::physics {

// satcal (satcal-5a.f90 lines 29-175)
void satcal(int npnts, double* th_p, double* pk_p, double* exk_p, double* q_k_p, double* the_k_p, double* qse_k_p, double* qs_p, double* thdds_p) {
  using planet_constants_mod::cp;
  using planet_constants_mod::rv;
  using planet_constants_mod::ls;
  using water_constants_mod::lc;
  using water_constants_mod::tm;
  V1<double> th{th_p, 1};
  V1<double> pk{pk_p, 1};
  V1<double> exk{exk_p, 1};
  V1<double> q_k{q_k_p, 1};
  V1<double> the_k{the_k_p, 1};
  V1<double> qse_k{qse_k_p, 1};
  V1<double> qs{qs_p, 1};
  V1<double> thdds{thdds_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "SATCAL";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] double l = uninit_value<double>();
  [[maybe_unused]] A1<double> t_fg(1, npnts);
  [[maybe_unused]] A1<double> th_fg(1, npnts);
  [[maybe_unused]] double dqbydt = uninit_value<double>();
  [[maybe_unused]] A1<double> cpexk(1, npnts);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = npnts;
  for (i = 1; i <= _e1; ++i) {
    th_fg(i) = the_k(i);
    t_fg(i) = (th_fg(i) * exk(i));
    qs(i) = qse_k(i);
    cpexk(i) = (cp * exk(i));
  } }
  { const int _e2 = 2;
  for (ic = 1; ic <= _e2; ++ic) {
    { const int _e3 = npnts;
    for (i = 1; i <= _e3; ++i) {
      if ((t_fg(i) > tm)) {
        l = lc;
      } else {
        l = ls;
      }
      dqbydt = ((l * qs(i)) / ((((exk(i) * rv) * th_fg(i)) * th_fg(i))));
      thdds(i) = ((((th(i) * cpexk(i)) - (l * (((qs(i) - q_k(i)) - (th_fg(i) * dqbydt)))))) / ((cpexk(i) + (l * dqbydt))));
      th_fg(i) = thdds(i);
      t_fg(i) = (th_fg(i) * exk(i));
    } }
    qsat(ptr(qs), ptr(t_fg), ptr(pk), npnts);
  } }
  return;
}

}  // namespace lfric::physics
