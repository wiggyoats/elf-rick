// raise_error (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "physics/comorph/gen/raise_error.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::cm {

// raise_fatal (raise_error.f90 lines 35-57)
void raise_fatal(std::string routinename_in, std::string error_message) {
  [[maybe_unused]] int error_code = uninit_value<int>();
  throw std::runtime_error("raise_fatal: lines 52-56 not ported (not run in the BOMEX reference)");
}

}  // namespace lfric::physics::cm
