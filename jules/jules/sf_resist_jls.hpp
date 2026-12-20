// sf_resist (JULES jules/science/surface/sf_resist_jls.f90): surface moisture flux resistance factors
// for land tiles. Not ported: l_soil_evap_irrig_separate (module default .false. and not settable in the
// cases here; throws if set, see sf_resist_jls.cpp).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// vshr is the (t_i_length, t_j_length) field; every other array is dimensioned (land_pts).
// resfs_stom is only written (and may be an empty V1) when l_et_stom or l_et_stom_surft.
void sf_resist(int land_pts, int surft_pts, V1<int> land_index, V1<int> surft_index, bool cansnowtile,
               V1<double> canopy, V1<double> catch_, V1<double> ch, V1<double> dq, V1<double> epdt,
               V1<double> flake, V1<double> gc, V1<double> gcan_snow, V1<double> gc_stom_surft,
               V1<double> gc_irr_surft, V1<double> frac_irr_surft, V1<double> snowdep_surft,
               V1<double> snow_surft, V2<double> vshr, V1<double> tstar, V1<double> fracaero_t,
               V1<double> fracaero_s, V1<double> resfs, V1<double> resft, V1<double> resfs_stom,
               bool l_et_stom, bool l_et_stom_surft);

}  // namespace lfric::physics
