// kmkh (UM boundary_layer/kmkh.f90): combines the local and non-local exchange coefficients.
#pragma once

#include "support/farray.hpp"
#include "science/physics_schemes/um/modules/bl_diags_mod.hpp"

namespace lfric::physics {

void kmkh(int n, int bl_levels, BLDiag& BL_diag, V1<int> ntml, V1<int> cumulus, V1<int> ntdsc, V1<int> sml_disc_inv,
          V1<int> dsc_disc_inv, V2<double> weight_1dbl, V2<double> weight_1dbl_rho, V2<double> rhokm, V2<double> rhokh,
          V2<double> rhokmz, V2<double> rhokhz, V2<double> rhokm_top, V2<double> rhokh_top, V2<double> tke_loc);

}  // namespace lfric::physics
