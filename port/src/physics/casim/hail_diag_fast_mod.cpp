// hail_diag_fast_mod (hail_diag_fast_mod.f90): hail diagnostics are not part of the tested configuration.
#include "physics/casim/hail_diag_fast_mod.hpp"

namespace lfric::physics::casim {

void diagnose_hail_fast(int, int, int, V2<double>, double&, double&, double&, int&) {
  throw std::runtime_error("diagnose_hail_fast: hail diagnostic not ported");
}

}  // namespace lfric::physics::casim
