// asad_steady (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_steady.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// asad_steady (asad_steady.f90 lines 81-334)
void asad_steady(int kl) {
  const int n_o3 = 1;
  const int n_oh = 2;
  const int n_ho2 = 3;
  const int n_no = 4;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_STEADY";
  [[maybe_unused]] int jr = uninit_value<int>();
  [[maybe_unused]] int ix = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] A1<double> ssnum(1, kl);
  [[maybe_unused]] A1<double> ssden(1, kl);
  [[maybe_unused]] A2<double> dssnum(1, kl, 1, 4);
  [[maybe_unused]] A2<double> dssden(1, kl, 1, 4);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  throw std::runtime_error("asad_steady: lines 128-333 not ported (not run in the BOMEX reference)");
}

}  // namespace lfric::physics::uk
