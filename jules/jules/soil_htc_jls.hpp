// soil_htc (JULES jules/science/soil/soil_htc_jls_mod.f90): soil temperature and freezing/thawing update.
// Not ported (throws): l_bedrock (bedrock), l_bgc_heat (heat from respiration; needs dim_cslayer).
// l_irrig_dmd = .false.: dropped argument sthu_irr (and the sthu_b / sthu_irr code). Calls heat_con
// (heat_con_jls_mod.hpp) and gauss (gauss_jls.hpp). Kept: dim_cs1, resp_s_soilt (unused while l_bgc_heat is off).
// Dummy shapes: hcon and w_flux are declared (npnts,0:nshyd) in the Fortran: the view passed in must start at
// level 0 (its dim-2 lower bound is rebound to 0 inside). Other 2-D arrays are (npnts,nshyd) (1-based).
// tsoil_deep_gb is (npnts,ns_deep), only used with l_bedrock. Any 2-D view must be contiguous
// (stride in dim 2 = its n1), e.g. a (:,m,:) slice of a (npnts,1,nshyd) array with nsoilt = 1.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void soil_htc(int npnts, int nshyd, int nsurft, int soil_pts, double timestep, V1<int> soil_index,
              V1<int> surft_pts, V2<int> surft_index, V2<int> nsnow, V2<double> bexp, V1<double> dz,
              V2<double> tile_frac, V1<double> non_lake_frac, V2<double> hcap, V2<double> hcon,
              V2<double> sathh, V2<double> smcl, V2<double> snowdepth, V1<double> surf_ht_flux,
              V2<double> v_sat, V2<double> w_flux, V2<double> sthf, V2<double> sthu, V2<double> tsoil,
              V2<double> tsoil_deep_gb, int dim_cs1, V3<double> resp_s_soilt);

}  // namespace lfric::physics
