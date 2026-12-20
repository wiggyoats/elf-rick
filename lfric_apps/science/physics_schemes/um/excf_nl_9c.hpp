// excf_nl_9c (UM boundary_layer/excf_nl_9c.f90): non-local boundary layer exchange coefficients.
#pragma once

#include "support/farray.hpp"
#include "science/physics_schemes/um/modules/bl_diags_mod.hpp"

namespace lfric::physics {

void excf_nl_9c(int n, int bl_levels, BLDiag& BL_diag, V2<double> rdz, V2<double> z_uv, V2<double> z_tq,
                V2<double> rho_mix, V2<double> rho_wet_tq, V1<double> rhostar_gb, V1<double> v_s, V1<double> fb_surf,
                V1<double> zhpar, V1<double> zh_prev, V1<double> z_lcl, V2<double> btm, V2<double> bqm,
                V2<double> btm_cld, V2<double> bqm_cld, V1<double> cf_sml, V1<double> cf_dsc,
                V1<double> bflux_surf, V1<double> bflux_surf_sat, V1<double> zeta_s, V1<double> svl_diff_frac,
                V1<double> df_top_over_cp, V1<double> zeta_r, V1<double> bt_top, V1<double> btt_top,
                V1<double> btc_top, V1<double> db_top, V1<double> db_top_cld, V1<double> chi_s_top,
                V1<double> br_fback, V1<double> df_dsct_over_cp, V1<double> zeta_r_dsc, V1<double> bt_dsct,
                V1<double> btt_dsct, V1<double> db_dsct, V1<double> db_dsct_cld, V1<double> chi_s_dsct,
                V1<double> br_fback_dsc, V2<double> db_ga_dry, V2<double> db_noga_dry, V2<double> db_ga_cld,
                V2<double> db_noga_cld, V1<double> dsl_sml, V1<double> dqw_sml, V1<double> dsl_dsc,
                V1<double> dqw_dsc, V2<double> ft_nt, V2<double> fq_nt, V2<double> sl, V2<double> qw,
                V1<int> dsc_removed, V1<int> dsc, V1<int> cumulus, V1<int> coupled, V1<int> ntml, V1<double> zh,
                V1<double> zhsc, V1<double> dscdepth, V1<int> ntdsc, V1<double> zc, V1<double> zc_dsc,
                V1<double> ft_nt_zh, V1<double> ft_nt_zhsc, V1<double> fq_nt_zh, V1<double> fq_nt_zhsc,
                V1<double> dzh, V2<double> rhokm, V2<double> rhokh, V2<double> rhokm_top, V2<double> rhokh_top,
                V1<double> rhokh_top_ent, V1<double> rhokh_dsct_ent, V1<double> rhokh_surf_ent, V2<double> rhof2,
                V2<double> rhofsc, V2<double> f_ngstress, V2<double> tke_nl, V1<double> zdsc_base,
                V1<int> nbdsc);

}  // namespace lfric::physics
