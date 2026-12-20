// soil_evap (JULES jules/science/surface/soil_evap_jls.f90): add the bare-soil conductance under the canopy
// and adjust the soil-layer extraction weights.
//
// Not passed: the irrigation arguments (frac_irr, gsoil_nir, gs_nir, wt_ext_nir, gsoil_irr, gs_irr,
// wt_ext_irr): l_irrig_dmd and l_soil_evap_irrig_separate are .FALSE. in LFRic, so they are never used.
// irrig_tile is passed as the Fortran passes it (physiol: irrig_tile(n), imdi in LFRic).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void soil_evap(int npnts, int nshyd, int surft_pts, V1<int> surft_index, int irrig_tile, V1<double> gsoil,
               V1<double> lai, V1<double> gs, V2<double> wt_ext, V1<double> fsoil);

}  // namespace lfric::physics
