// cso2o3_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/cso2o3_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/gen/acso3w_mod.hpp"
#include "physics/ukca/gen/acssrw_mod.hpp"

namespace lfric::physics::uk {

// cso2o3 (cso2o3_mod.f90 lines 47-83)
void cso2o3(double* ao2sr_p, double* ao3_p, double tempc, double tspo2, int jw, int jpwav) {
  V1<double> ao2sr{ao2sr_p, 1};
  V1<double> ao3{ao3_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "CSO2O3";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (((jw >= 84) && (jw <= 102))) {
    acso3w(jw, tempc, jpwav, ptr(ao3));
  }
  if (((jw >= 46) && (jw <= 62))) {
    acssrw(tspo2, jw, jpwav, ptr(ao2sr));
  }
  return;
}

}  // namespace lfric::physics::uk
