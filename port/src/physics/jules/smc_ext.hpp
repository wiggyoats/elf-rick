// smc_ext (JULES jules/science/surface/smc_ext_jls_mod.f90): soil moisture availability factor and the
// extraction of water from each soil layer.
//
// Not ported (throws): fsmc_shape == 1 (psi_from_sthu) and stomata_model == stomata_sox.
// bexp and sathh are therefore never read; they are kept for the argument list.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void smc_ext(int npnts, int nshyd, int surft_pts, V1<int> surft_index, int ft, V2<double> f_root, V2<double> sthu,
             V2<double> v_open, V2<double> v_sat, V2<double> v_close, V2<double> bexp, V2<double> sathh,
             V2<double> wt_ext, V1<double> fsmc, V1<double> psi_root_zone_sox);

}  // namespace lfric::physics
