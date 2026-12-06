// def_qy (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/def_qy.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// allocate_qy (def_qy.f90 lines 32-41)
void allocate_qy(strqy& photol, int n_profile, int n_layer, int n_wl) {
  if ((!photol.qy.allocated())) photol.qy.allocate(1, n_profile, 1, n_layer, 1, n_wl);
}

}  // namespace lfric::physics
