// ice_htc (JULES jules/science/soil/ice_htc_jls_mod.f90): sub-surface temperatures of land ice.
// Both l_land_ice_imp branches ported (module jules_surface_mod::l_land_ice_imp, set by
// jules_surface_mod::init_land_ice(nml)). All dummy arguments kept. Calls gauss (gauss_jls.hpp).
// tsoil is a (npnts,nshyd) view, dz(nshyd).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void ice_htc(int lice_pts, int npnts, int nshyd, double timestep, V1<int> lice_index, V1<double> dz,
             V1<double> surf_ht_flux, V2<double> tsoil);

}  // namespace lfric::physics
