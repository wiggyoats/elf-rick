// kmkhz_9c (UM boundary_layer/kmkhz_9c.f90): non-local boundary layer scheme (K-profile, 9C).
#pragma once

#include "support/farray.hpp"
#include "science/physics_schemes/um/modules/bl_diags_mod.hpp"

namespace lfric::physics {

void kmkhz_9c(int n, int bl_levels, BLDiag& BL_diag, V2<double> p, V2<double> rho_wet_tq, V2<double> rho_mix,
              V2<double> rho_mix_tq, V2<double> t, V2<double> q, V2<double> qcl, V2<double> qcf, V2<double> cf,
              V2<double> qw, V2<double> tl, V2<double> dzl, V2<double> rdz, V2<double> z_tq, V2<double> z_uv,
              V3<double> rad_hr, V3<double> micro_tends, V2<double> bt, V2<double> bq, V2<double> btm, V2<double> bqm,
              V2<double> dqsdt, V2<double> btm_cld, V2<double> bqm_cld, V2<double> a_qs, V2<double> a_qsm,
              V2<double> a_dqsdtm, V1<double> v_s, V1<double> fb_surf, V1<double> rhostar_gb, V1<int> ntpar,
              V1<double> zh_prev, V1<double> zhpar, V1<double> z_lcl, double zmaxb_for_dsc, double zmaxt_for_dsc,
              V1<int> l_shallow, V2<double> ftl, V2<double> fqw, V1<double> zh, V1<double> dzh, V1<int> cumulus,
              V1<int> ntml, V2<double> w, V2<double> etadot, V1<double> t1_sd, V1<double> q1_sd, V2<double> rhokm,
              V2<double> rhokh, V2<double> rhokm_top, V2<double> rhokh_top, V1<double> zhsc, V1<double> zdsc_base,
              V1<int> unstable, V1<int> dsc, V1<int> coupled, V1<int> sml_disc_inv, V1<int> dsc_disc_inv,
              V1<int> ntdsc, V1<int> nbdsc, V2<double> f_ngstress, V2<double> tke_nl, V1<double> grad_t_adj,
              V1<double> grad_q_adj, V2<double> rhof2, V2<double> rhofsc, V2<double> ft_nt, V2<double> fq_nt,
              V1<double> ft_nt_dscb, V1<double> fq_nt_dscb, V1<double> tothf_zh, V1<double> tothf_zhsc,
              V1<double> totqf_zh, V1<double> totqf_zhsc, V1<int> kent, V2<double> we_lim, V2<double> t_frac_tr,
              V2<double> zrzi_tr, V1<int> kent_dsc, V2<double> we_lim_dsc, V2<double> t_frac_dsc_tr,
              V2<double> zrzi_dsc_tr, V1<int> k_plume);

}  // namespace lfric::physics
