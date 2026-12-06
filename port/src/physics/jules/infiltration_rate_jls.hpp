// infiltration_rate (JULES jules/science/soil/infiltration_rate_mod.f90): maximum surface infiltration rates.
// Dummy list unchanged: surft_pts(ntype), surft_index(land_pts,ntype), satcon_soilt_sfc(land_pts,nsoilt),
// frac(land_pts,ntype), infil_surft(land_pts,nsurft) OUT. Module state: pftparm::infil_f and nvegparm::infil_nvg
// (init: pftparm::init_infil(nml), nvegparm::init_infil(nml)), jules_surface_types_mod npft/ntype
// (nsoilt, the ancil_info module variable, is taken from the 2nd extent of satcon_soilt_sfc; 1 when unknown).
// Both l_aggregate branches are ported (l_aggregate is constexpr .false.).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void infiltration_rate(int land_pts, int nsurft, V1<int> surft_pts, V2<int> surft_index,
                       V2<double> satcon_soilt_sfc, V2<double> frac, V2<double> infil_surft);

}  // namespace lfric::physics
