// water_loading_mod-6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/water_loading_mod-6a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"

namespace lfric::physics {

// water_loading (water_loading_mod-6a.f90 lines 53-122)
void water_loading(int npnts, double* qclek_p, double* qcfek_p, double* qclpk_p, double* qcfpk_p, double* watldek_p, double* watldpk_p, int* idx_p, int ni) {
  using cv_run_mod::cnv_wat_load_opt;
  V1<double> qclek{qclek_p, 1};
  V1<double> qcfek{qcfek_p, 1};
  V1<double> qclpk{qclpk_p, 1};
  V1<double> qcfpk{qcfpk_p, 1};
  V1<double> watldek{watldek_p, 1};
  V1<double> watldpk{watldpk_p, 1};
  V1<int> idx{idx_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "WATER_LOADING";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const auto _c1 = cnv_wat_load_opt;
  if (_c1 == 0) {
    { const int _e2 = ni;
    for (m = 1; m <= _e2; ++m) {
      i = idx(m);
      watldek(i) = 0.0;
      watldpk(i) = 0.0;
    } }
  }
  else if (_c1 == 1) {
    { const int _e3 = ni;
    for (m = 1; m <= _e3; ++m) {
      i = idx(m);
      watldek(i) = (qclek(i) + qcfek(i));
      watldpk(i) = (qclpk(i) + qcfpk(i));
    } }
  }
  }
  return;
}

}  // namespace lfric::physics
