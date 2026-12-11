// ukca_photol (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_photol.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"

namespace lfric::physics::uk {

// ukca_photol (ukca_photol.f90 lines 51-83)
void ukca_photol(double* prt_p, int n_points) {
  using asad_mod::rk;
  using asad_mod::nprkx;
  using asad_mod::jppj;
  V2<double> prt{prt_p, 1, (n_points), 1, (jppj)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_PHOTOL";
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int jr = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_points;
  for (jl = 1; jl <= _e1; ++jl) {
    { const int _e2 = jppj;
    for (jr = 1; jr <= _e2; ++jr) {
      rk(jl, nprkx(jr)) = prt(jl, jr);
    } }
  } }
  return;
}

}  // namespace lfric::physics::uk
