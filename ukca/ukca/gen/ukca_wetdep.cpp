// ukca_wetdep (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_wetdep.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"

namespace lfric::physics::uk {

// ukca_wetdep (ukca_wetdep.f90 lines 52-89)
void ukca_wetdep(double* wetrt_p, int n_points) {
  using asad_mod::ndepw;
  using asad_mod::nldepw;
  using asad_mod::dpw;
  using asad_mod::jpdw;
  V2<double> wetrt{wetrt_p, 1, (n_points), 1, (jpdw)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_WETDEP";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int js = uninit_value<int>();
  [[maybe_unused]] int nspec = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = ndepw;
  for (js = 1; js <= _e1; ++js) {
    nspec = nldepw(js);
    { const int _e2 = n_points;
    for (i = 1; i <= _e2; ++i) {
      dpw(i, nspec) = wetrt(i, js);
    } }
  } }
  return;
}

}  // namespace lfric::physics::uk
