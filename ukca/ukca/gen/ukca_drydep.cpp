// ukca_drydep (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_drydep.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"

namespace lfric::physics::uk {

// ukca_drydep (ukca_drydep.f90 lines 51-102)
void ukca_drydep(int nlev, double* dryrt_p, int n_points) {
  using asad_mod::ndepd;
  using asad_mod::nldepd;
  using asad_mod::dpd;
  using asad_mod::jpdd;
  using ukca_config_specification_mod::ukca_config;
  V2<double> dryrt{dryrt_p, 1, (n_points), 1, (jpdd)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_DRYDEP";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int js = uninit_value<int>();
  [[maybe_unused]] int nspec = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (((nlev == 1) || ukca_config.l_ukca_intdd)) {
    { const int _e1 = ndepd;
    for (js = 1; js <= _e1; ++js) {
      nspec = nldepd(js);
      { const int _e2 = n_points;
      for (i = 1; i <= _e2; ++i) {
        dpd(i, nspec) = dryrt(i, js);
      } }
    } }
  } else {
    throw std::runtime_error("ukca_drydep: lines 91-96 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::uk
