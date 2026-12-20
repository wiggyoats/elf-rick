// ex_coef (UM boundary_layer/ex_coef.f90): local turbulent mixing coefficients.
#pragma once

#include "support/farray.hpp"
#include "science/physics_schemes/um/modules/bl_diags_mod.hpp"

namespace lfric::physics {

void ex_coef(int n, int bl_levels, int k_log_layr, BLDiag& BL_diag, V1<double> sigma_h, V1<double> flandg,
             V2<double> dvdzm, V2<double> ri, V2<double> rho_wet_tq, V2<double> z_uv, V2<double> z_tq, V1<double> z0m,
             V1<double> zhnl, V1<double> zhpar, V1<double> zhsc, V1<double> zdsc_base, V1<int> ntpar, V1<int> ntml_nl,
             V1<int> ntdsc, V1<int> nbdsc, V1<double> cumulus_cth, V2<double> rmlmax2, V2<double> rneutml_sq,
             V1<double> delta_smag, V1<int> cumulus, V2<double> weight_1dbl, double& lambda_min, V1<double> zh_local,
             V1<int> ntml_local, V2<double> elm, V2<double> elh, V2<double> elh_rho, V2<double> rhokm, V2<double> rhokh,
             V2<double> fm_3d, V2<double> fh_3d, V2<double> tke_loc);

}  // namespace lfric::physics
