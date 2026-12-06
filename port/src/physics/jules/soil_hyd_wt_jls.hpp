// soil_hyd_wt (JULES jules/science/soil/soil_hyd_wt_mod.f90): deep-layer moisture and water table update,
// base flow, slow runoff, drainage and surface runoff increments.
// Water-tracer arguments dropped (l_wtrac_jls = .false.): n_wtrac_jls, fw_wtrac, w_flux_wtrac, surf_roff_wtrac,
// qbase_l_wtrac, sthzw_wtrac, slow_runoff_wtrac, qbase_wtrac, surf_roff_inc_wtrac. Everything else is in the
// Fortran order. Ranks: bexp, sathh, smclsat, v_sat, smcl (npnts,nshyd); w_flux (npnts,0:nshyd) (lower bound 0 in
// dim 2); qbase_l (npnts,nshyd+1); all others (npnts). slow_runoff and drain are only set when
// stf_slow_runoff; qbase only when l_top (the Fortran leaves them otherwise untouched).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void soil_hyd_wt(int npnts, int nshyd, int soil_pts, int curr_soilt, int nsoilt, double timestep,
                 bool stf_slow_runoff, bool l_top, V1<int> soil_index, V2<double> bexp, V1<double> fw,
                 V2<double> sathh, V2<double> smclsat, V1<double> smclsatzw, V2<double> v_sat, V2<double> w_flux,
                 V2<double> smcl, V1<double> surf_roff, V2<double> qbase_l, V1<double> smclzw, V1<double> zw,
                 V1<double> slow_runoff, V1<double> drain, V1<double> qbase, V1<double> sthzw,
                 V1<double> surf_roff_inc);

}  // namespace lfric::physics
