// acsdbrm_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/acsdbrm_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// acsdbrm (acsdbrm_mod.f90 lines 46-89)
void acsdbrm(double t, double* adbrm_p) {
  V1<double> adbrm{adbrm_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ACSDBRM";
  static lg first = true;
  [[maybe_unused]] double tc = uninit_value<double>();
  [[maybe_unused]] static A1<double> adbrm298(1, 29);
  static A1<double> b = mk1<double>(1, {(-0.0006464), (-0.0015756), (-0.0019648), (-0.0018544), (-0.0017320), (-0.0015870), (-0.0013920), (-0.0011112), (-0.0007392), (-0.0002424), 0.0002150, 0.0006350, 0.0012332, 0.0018720, 0.0024300, 0.0030872, 0.0038616, 0.0046850, 0.0054876, 0.0063066, 0.0073240, 0.0081658, 0.0092548, 0.0114284, 0.0132280, 0.0146400, 0.0157800, 0.0179040, 0.0227640});
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (first) {
    for (int _i1 = 1; _i1 <= 29; ++_i1)
      adbrm298(_i1) = adbrm((_i1 - (1) + (65)));
    first = false;
  }
  tc = (fmin2(fmax2(t, 250.0), 348.0) - 298.0);
  for (int _i2 = 65; _i2 <= 93; ++_i2)
    adbrm(_i2) = (adbrm298((_i2 - (65) + (1))) * std::exp((b((_i2 - (65) + (1))) * tc)));
  return;
}

}  // namespace lfric::physics::uk
