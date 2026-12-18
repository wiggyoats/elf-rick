// ukca_mode_diags_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_mode_diags_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// ukca_mode_diags_alloc (ukca_mode_diags_mod.f90 lines 78-110)
void ukca_mode_diags_alloc(int nbox) {
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_MODE_DIAGS_ALLOC";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  throw std::runtime_error("ukca_mode_diags_alloc: lines 97-108 not ported (not run in the BOMEX reference)");
}

}  // namespace lfric::physics::uk
