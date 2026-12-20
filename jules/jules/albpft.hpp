// albpft (JULES jules/science/radiation/albpft_jls_mod.f90): albedo and canopy radiation profiles of the
// plant functional types (two-stream).
//
// can_rad_mod is passed in place of the USEd jules_vegetation_mod variable. Not ported (throws):
// albpft_call /= 0 (l_albedo_obs: albpft_jls_mod.hpp's generated albpft does those), l_rp2, orient other than 0 / 1. albobs_scaling_surft is therefore
// never used and is not passed.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// surft_pts(ntype), surft_index(land_pts,ntype), albudir/albudif(land_pts,2,npft), lai_physical(land_pts,npft),
// alb_type(land_pts,ntype,4), fapar_*/fsun (land_pts,npft,ilayers).
void albpft(bool l_getprofile, int land_pts, int ilayers, int albpft_call, int can_rad_mod, V1<int> surft_pts,
            V2<int> surft_index, V1<double> cosz_gb, V2<double> lai_physical, V3<double> albudir, V3<double> albudif,
            V3<double> alb_type, V3<double> fapar_dir, V3<double> fapar_dif, V3<double> fapar_dir2dif,
            V3<double> fapar_dif2dif, V3<double> fapar_dir2dir, V3<double> fsun);

}  // namespace lfric::physics
