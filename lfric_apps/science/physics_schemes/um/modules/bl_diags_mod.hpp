// Mirror of bl_diags_mod (UM): BL_diag, with the diagnostics the explicit
// boundary layer run in lfric_atm switches on (the kernel sets l_tke, l_elm3d
// and l_gradrich; every stash-driven flag is false because no STASH request
// is made, so those diagnostic stores are not ported).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

struct BLDiag {
  bool l_tke = false, l_elm3d = false, l_gradrich = false, l_weight1d = false;
  bool l_request_tke = false;  // set by um_ukca_init when UKCA asks for the BL TKE
  A2<double> tke, elm3d, gradrich, weight1d;  // (1:seg_len, 1:bl_levels)
};

namespace bl_diags_mod {
// The module's bl_diag (the UKCA set-up reads and sets its request flags).
inline BLDiag bl_diag;
}  // namespace bl_diags_mod

}  // namespace lfric::physics
