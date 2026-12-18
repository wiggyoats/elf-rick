// jules_ssi_sf_implicit (JULES jules/science/surface/jules_ssi_sf_implicit.jls.f90): implicit sea and
// sea-ice surface update (single ice category, new sea-ice temperature code, no water tracers).

#pragma once

#include "physics/jules/sf_diags_mod.hpp"
#include "physics/um/farray.hpp"

namespace lfric::physics {

void jules_ssi_sf_implicit(int nice, int nice_use, V2<double> flandg, V2<double> ice_fract, V3<double> ice_fract_ncat,
                           V3<double> ice_fract_cat_use, V3<double> di_ncat, V2<double> sstfrz, V2<double> lw_down,
                           bool l_correct, V3<double> fqw_ice, V3<double> ftl_ice, V3<double> tstar_sice_cat,
                           V2<double> tstar_ssi, V2<double> tstar_sea, V3<double> radnet_sice, V3<double> ti,
                           strnewsfdiag& sf_diag, V2<double> ti_gb, V3<double> sea_ice_htf,
                           V3<double> surf_ht_flux_sice, V2<double> tstar_sice, V2<double> e_sea, V2<double> h_sea,
                           V3<double> ei_sice, V2<double> surf_ht_flux_sice_sm, V2<double> ei_sice_sm,
                           V2<double> tstar_ssi_old, V3<double> sice_melt, V2<int> ocn_cpl_point,
                           V1<int> sice_pts_ncat, int sice_pts, V2<double> sw_sicat,
                           // arguments used by the sea-ice part
                           double r_gamma, V3<double> alpha1_sice, V3<double> ashtf_prime,
                           V2<double> dtrdz_charney_grid_1, V3<double> rhokh_sice, V2<double> fqw_1,
                           V2<double> ftl_1, V3<double> dtstar_sice, V1<int> ssi_index, V1<int> sice_index,
                           V2<int> sice_index_ncat, V2<double> fssi_ij, V1<double> sice_frac,
                           V2<double> sice_frac_ncat, V2<double> dtstar_sea);

}  // namespace lfric::physics
