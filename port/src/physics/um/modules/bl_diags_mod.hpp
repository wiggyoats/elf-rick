// Mirror of bl_diags_mod (UM): BL_diag, with the diagnostics the explicit
// boundary layer run in lfric_atm switches on (the kernel sets l_tke, l_elm3d
// and l_gradrich; every stash-driven flag is false because no STASH request
// is made, so those diagnostic stores are not ported).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

struct BLDiag {
  bool l_tke = false, l_elm3d = false, l_gradrich = false, l_weight1d = false;
  A2<double> tke, elm3d, gradrich, weight1d;  // (1:seg_len, 1:bl_levels)
};

}  // namespace lfric::physics
