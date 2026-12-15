// quanto12_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/quanto12_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// quanto12 (quanto12_mod.f90 lines 48-87)
void quanto12(double t, int jpwav, double* wavenm_p, double* qeo1d_p) {
  V1<double> wavenm{wavenm_p, 1};
  V1<double> qeo1d{qeo1d_p, 1};
  A1<double> phi1da = mk1<double>(1, {1.01, 2.45, 16.55, 13.82, 11.8});
  A1<double> phi1db = mk1<double>(1, {3.93, 294.2, 846.3, 1061.9, 1435.0});
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "QUANTO12";
  [[maybe_unused]] double phifac = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  phifac = (6.626e-34 * 2.99e10);
  for (int _i1 = 1; _i1 <= 85; ++_i1)
    qeo1d(_i1) = 0.9;
  for (int _i2 = 86; _i2 <= 93; ++_i2)
    qeo1d(_i2) = (1.98 - ((301.0 / wavenm(_i2))));
  for (int _i3 = 94; _i3 <= 98; ++_i3)
    qeo1d(_i3) = (phi1da((_i3 - (94) + (1))) * std::exp((((-(phi1db((_i3 - (94) + (1))) * phifac))) / ((1.38e-23 * t)))));
  for (int _i4 = 99; _i4 <= jpwav; ++_i4)
    qeo1d(_i4) = 0.0;
  return;
}

}  // namespace lfric::physics::uk
