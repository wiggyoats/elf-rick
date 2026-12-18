// acso3_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/acso3_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// acso3 (acso3_mod.f90 lines 61-121)
void acso3(double t, int jpwav, double* ao3_p) {
  V1<double> ao3{ao3_p, 1};
  static A2<double> c = []() { A2<double> a(1, 3, 1, 19); const double xs[] = {9.6312e+0, 1.1875e-3, (-1.7386e-5), 8.3211e+0, 3.6495e-4, 2.4691e-6, 6.8810e+0, 2.4598e-4, 1.1692e-5, 5.3744e+0, 1.0325e-3, 1.2573e-6, 3.9575e+0, 1.6851e-3, (-6.8648e-6), 2.7095e+0, 1.4502e-3, (-2.8925e-6), 1.7464e+0, 8.9350e-4, 3.5914e-6, 1.0574e+0, 7.8270e-4, 2.0024e-6, 5.9574e+0, 4.9448e-3, 3.6589e-5, 3.2348e+0, 3.5392e-3, 2.4769e-5, 1.7164e+0, 2.4542e-3, 1.6913e-5, 8.9612e+0, 1.4121e-2, 1.2498e-4, 4.5004e+0, 8.4327e-3, 7.8903e-5, 2.1866e+0, 4.8343e-3, 5.1970e-5, 1.0071e+1, 3.3409e-2, 2.6621e-4, 5.0848e+0, 1.8178e-2, 1.6301e-4, 2.1233e+0, 8.8453e-3, 1.2633e-4, 8.2861e+0, 4.2692e-2, 8.7057e-4, 2.9415e+0, 5.3051e-2, 3.4964e-4}; for (std::size_t i = 0; i < a.v.size() && i < sizeof(xs) / sizeof(xs[0]); ++i) a.v[i] = xs[i]; return a; }();
  A1<double> n = mk1<double>(1, {18.0, 18.0, 18.0, 18.0, 18.0, 18.0, 18.0, 18.0, 19.0, 19.0, 19.0, 20.0, 20.0, 20.0, 21.0, 21.0, 21.0, 22.0, 22.0});
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ACSO3";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double tc = uninit_value<double>();
  [[maybe_unused]] double tm230 = uninit_value<double>();
  [[maybe_unused]] double tm2302 = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  tc = t;
  if ((tc > 298.0)) tc = 298.0;
  if ((tc < 203.0)) tc = 203.0;
  tm230 = (tc - 230.0);
  tm2302 = (tm230 * tm230);
  for (int _i1 = 84; _i1 <= 102; ++_i1)
    ao3(_i1) = ((((c(1, (_i1 - (84) + (1))) + (c(2, (_i1 - (84) + (1))) * tm230)) + (c(3, (_i1 - (84) + (1))) * tm2302))) * (frpow(10.0, ((-n((_i1 - (84) + (1))))))));
  return;
}

}  // namespace lfric::physics::uk
