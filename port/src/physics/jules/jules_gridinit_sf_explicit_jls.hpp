// jules_gridinit_sf_explicit (JULES jules/science/surface/jules_gridinit_sf_explicit_jls.f90):
// initialisation of the grid-box quantities for the explicit surface scheme.
#pragma once

#include "physics/jules/sf_diags_mod.hpp"
#include "physics/um/farray.hpp"

namespace lfric::physics {

void jules_gridinit_sf_explicit(V2<double> flandg, V2<double> pstar, V2<double> tstar, V2<double> u_1_px,
                                V2<double> v_1_px, V2<double> u_0_px, V2<double> v_0_px, strnewsfdiag& sf_diag,
                                V2<double> fqw_1, V2<double> ftl_1, V2<double> flandfac, V2<double> fseafac,
                                V2<double> cdr10m, V2<double> t1_sd, V2<double> q1_sd, V2<double> rhostar,
                                V2<double> vshr, V2<double> vshr_land, V2<double> vshr_ssi, V2<int> mapi, V2<int> mapj,
                                int stencil_i, int stencil_j, V2<double> flandg_all = {},
                                V2<double> u_1_all = {}, V2<double> v_1_all = {}, V2<double> u_0_all = {},
                                V2<double> v_0_all = {});

}  // namespace lfric::physics
