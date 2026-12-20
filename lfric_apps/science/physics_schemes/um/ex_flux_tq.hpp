// ex_flux_tq (UM boundary_layer/ex_flux_tq.f90): explicit fluxes of TL and QW.
#pragma once

#include "support/farray.hpp"
#include "science/physics_schemes/um/modules/bl_diags_mod.hpp"

namespace lfric::physics {

void ex_flux_tq(int n, int bl_levels, BLDiag& BL_diag, V2<double> tl, V2<double> qw, V2<double> rdz, V2<double> rhokh,
                V2<double> rhokhz, V1<double> grad_t_adj, V1<double> grad_q_adj, V2<double> rhof2, V2<double> rhofsc,
                V2<double> ft_nt, V2<double> fq_nt, V1<double> ft_nt_dscb, V1<double> fq_nt_dscb, V1<double> tothf_zh,
                V1<double> tothf_zhsc, V1<double> totqf_zh, V1<double> totqf_zhsc, V2<double> weight_1dbl,
                V1<int> ntml, V1<int> ntdsc, V1<int> nbdsc, V2<double> ftl, V2<double> fqw);

}  // namespace lfric::physics
