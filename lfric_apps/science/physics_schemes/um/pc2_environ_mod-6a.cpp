// pc2_environ_mod-6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/pc2_environ_mod-6a.hpp"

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

// pc2_environ (pc2_environ_mod-6a.f90 lines 44-232)
void pc2_environ(int npnts, double* qclek_p, double* qclekp1_p, double* qcfek_p, double* qcfekp1_p, double* cflek_p, double* cflekp1_p, double* cffek_p, double* cffekp1_p, double* qclpk_p, double* qcfpk_p, double* dqclek_p, double* dqcfek_p, double* dqclekp1_p, double* dqcfekp1_p, lg l_q_interact, lg* bterm_p, double* dcflek_p, double* dcffek_p, double* dbcfek_p, double* dcflekp1_p, double* dcffekp1_p, double* dbcfekp1_p, int* idx_p, int ni) {
  using cv_run_mod::eff_dcfl;
  using cv_run_mod::eff_dcff;
  V1<double> qclek{qclek_p, 1};
  V1<double> qclekp1{qclekp1_p, 1};
  V1<double> qcfek{qcfek_p, 1};
  V1<double> qcfekp1{qcfekp1_p, 1};
  V1<double> cflek{cflek_p, 1};
  V1<double> cflekp1{cflekp1_p, 1};
  V1<double> cffek{cffek_p, 1};
  V1<double> cffekp1{cffekp1_p, 1};
  V1<double> qclpk{qclpk_p, 1};
  V1<double> qcfpk{qcfpk_p, 1};
  V1<double> dqclek{dqclek_p, 1};
  V1<double> dqcfek{dqcfek_p, 1};
  V1<double> dqclekp1{dqclekp1_p, 1};
  V1<double> dqcfekp1{dqcfekp1_p, 1};
  V1<lg> bterm{bterm_p, 1};
  V1<double> dcflek{dcflek_p, 1};
  V1<double> dcffek{dcffek_p, 1};
  V1<double> dbcfek{dbcfek_p, 1};
  V1<double> dcflekp1{dcflekp1_p, 1};
  V1<double> dcffekp1{dcffekp1_p, 1};
  V1<double> dbcfekp1{dbcfekp1_p, 1};
  V1<int> idx{idx_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "PC2_ENVIRON";
  const double ls0 = 5.0e-5;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  [[maybe_unused]] double denom = uninit_value<double>();
  if (l_q_interact) {
    { const int _e1 = ni;
    for (m = 1; m <= _e1; ++m) {
      i = idx(m);
      denom = fmax2(((qclpk(i) - qclek(i))), ls0);
      dcflek(i) = (((eff_dcfl * dqclek(i)) * ((1.0 - cflek(i)))) / denom);
      if (bterm(i)) {
        denom = fmax2(((qclpk(i) - qclekp1(i))), ls0);
        dcflekp1(i) = (((eff_dcfl * dqclekp1(i)) * ((1.0 - cflekp1(i)))) / denom);
      } else {
        dcflekp1(i) = 0.0;
      }
      denom = fmax2(((qcfpk(i) - qcfek(i))), ls0);
      dcffek(i) = (((eff_dcff * dqcfek(i)) * ((1.0 - cffek(i)))) / denom);
      if (bterm(i)) {
        denom = fmax2(((qcfpk(i) - qcfekp1(i))), ls0);
        dcffekp1(i) = (((eff_dcff * dqcfekp1(i)) * ((1.0 - cffekp1(i)))) / denom);
      } else {
        dcffekp1(i) = 0.0;
      }
      dbcfek(i) = (dcflek(i) + dcffek(i));
      if (bterm(i)) {
        dbcfekp1(i) = (dcflekp1(i) + dcffekp1(i));
      } else {
        dbcfekp1(i) = 0.0;
      }
    } }
  } else {
    { const int _enp = ni;
    for (m = 1; m <= _enp; ++m) {
      i = idx(m);
      dcflek(i) = 0.0;
      dcflekp1(i) = 0.0;
      dcffek(i) = 0.0;
      dcffekp1(i) = 0.0;
      dbcfek(i) = 0.0;
      dbcfekp1(i) = 0.0;
    } }
  }
  return;
}

}  // namespace lfric::physics
