// soil_hyd (JULES jules/science/soil/soil_hyd_jls_mod.f90): soil water movement (Darcy fluxes, implicit
// tridiagonal solve, saturation/negative-moisture limits). Dummy list unchanged; ranks as the Fortran dummies:
// bexp, ext, sathh, v_sat, qbase_l(npnts,nshyd+1), smcl, sthu, smclsat (npnts,nshyd); ksz (npnts,0:nshyd) and
// w_flux (npnts,0:nshyd) have lower bound 0 in dim 2; dz(nshyd), zdepth(0:nshyd) (V1 with lo = 0); fw, sthzw,
// smclzw, smclsatzw (npnts).
// Not ported (throws): l_vg_soil (in hyd_con_ic / darcy_ic). Both l_holdwater branches are ported.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void soil_hyd(int npnts, int nshyd, int soil_pts, double timestep, bool l_top, bool l_soil_sat_down,
              V1<int> soil_index, V2<double> bexp, V1<double> dz, V2<double> ext, V1<double> fw, V2<double> ksz,
              V2<double> sathh, V1<double> sthzw, V2<double> v_sat, V2<double> qbase_l, V1<double> zdepth,
              V2<double> smcl, V2<double> sthu, V2<double> smclsat, V2<double> w_flux, V1<double> smclzw,
              V1<double> smclsatzw);

}  // namespace lfric::physics
