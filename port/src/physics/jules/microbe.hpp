// microbe (JULES jules/science/surface/microbe_jls.f90): soil respiration.
//
// sf_diag is not passed: its l_ftemp, l_fsth and l_fprf switches (strnewsfdiag members not yet in the C++
// port) are .FALSE. here. dim_cslayer (ancil_info) is passed explicitly.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// cs, resp_s (land_pts, dim_cslayer, dim_cs1); sthu, sthf, v_sat, v_crit, v_wilt, tsoil (land_pts, sm_levels).
void microbe(int land_pts, int dim_cs1, int dim_cslayer, bool& l_q10, V3<double> cs, V2<double> sthu,
             V2<double> sthf, V2<double> v_sat, V2<double> v_crit, V2<double> v_wilt, V2<double> tsoil,
             V3<double> resp_s, V1<double> veg_frac, V1<bool> l_soil_point);

}  // namespace lfric::physics
