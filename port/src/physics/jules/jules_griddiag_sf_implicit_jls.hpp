// jules_griddiag_sf_implicit (JULES jules/science/surface/jules_griddiag_sf_implicit_jls.f90): grid-box
// diagnostics after the implicit surface update (calls screen_tq). Sea points only.
#pragma once

#include "physics/jules/screen_tq_jls.hpp"
#include "physics/jules/sf_diags_mod.hpp"
#include "physics/um/farray.hpp"

namespace lfric::physics {

void jules_griddiag_sf_implicit(int land_pts, int nsurft, int nice_use, V2<double> flandg, V2<double> ice_fract,
                                V3<double> ice_fract_cat_use, V2<double> qw_1, V2<double> tl_1, V2<double> rhokh,
                                V2<double> z1, V2<double> z0hssi, V2<double> z0mssi, V2<double> chr1p5m_sice,
                                V2<double> ctctq1, V2<double> dqw1_1, V2<double> dtl1_1, bool l_correct,
                                V3<double> tstar_sice_cat, V2<double> tstar_ssi, V2<double> tstar_sea,
                                V2<double> fqw_1, V2<double> surf_ht_flux_land, V2<double> surf_ht_flux_sice_sm,
                                V2<double> ei_land, V2<double> ei_sice_sm, V2<double> tstar_land,
                                V2<double> ftl_1, V2<double> olr, V2<double> tscrndcl_ssi, V2<double> tstbtrans,
                                strnewsfdiag& sf_diag, V2<double> surf_ht_flux, V2<double> tstar, V2<double> ei,
                                V2<double> rhokh_mix, V2<double> pstar, V2<double> rho1, V2<double> f3_at_p, V2<double> ustargbm,
                                V2<double> tstar_ssi_old, ScreenTqLand* L = nullptr, V2<double> emis_surft = {});

}  // namespace lfric::physics
