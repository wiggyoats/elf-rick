// bdy_expl2 (UM boundary_layer/bdy_expl2.f90): the explicit boundary layer.
#pragma once

#include "support/farray.hpp"
#include "science/physics_schemes/um/modules/bl_diags_mod.hpp"

namespace lfric::physics {

// Arrays are (1:n[, levels]) with the Fortran's bounds; logicals are int 0/1.
void bdy_expl2(int n, int bl_levels, int land_pts, V1<int> land_index, V2<double> p_theta_levels,
               V2<double> r_theta_levels, V2<double> u_p, V2<double> v_p, V1<double> u_0_px, V1<double> v_0_px,
               V2<double> rho_mix, V2<double> rho_wet_tq, V2<double> rho_mix_tq, V2<double> dzl_charney,
               V2<double> rdz, V2<double> rdz_charney_grid, V2<double> z_tq, V2<double> z_uv, V1<double> rhostar,
               V2<double> bt, V2<double> bq, V2<double> bt_cld, V2<double> bq_cld, V2<double> bt_gb,
               V2<double> bq_gb, V2<double> a_qs, V2<double> a_dqsdt, V2<double> dqsdt, V1<double> recip_l_mo_sea,
               V1<double> flandg, V1<double> rib_gb, V1<double> sil_orog_land, V1<double> z0m_eff_gb,
               V2<double> cf_bulk, V2<double> q, V2<double> qcf, V2<double> qcl, V2<double> t, V2<double> qw,
               V2<double> tl, V3<double> rad_hr, V3<double> micro_tends, V1<double> fb_surf, V1<double> u_s,
               V1<double> pstar, V1<double> tstar, V1<double> zh_prev, V1<double> zhpar, V1<double> z_lcl,
               V1<double> ho2r2_orog, V1<double> sd_orog, V1<double> delta_smag, V1<double> max_diff,
               V2<double> rneutml_sq, V2<double> visc_m, V2<double> visc_h, BLDiag& BL_diag, V1<double> zh,
               V1<double> dzh, V1<int> ntml, V1<int> ntpar, V1<int> l_shallow, V1<int> cumulus, V2<double> fqw,
               V2<double> ftl, V2<double> rhokh, V2<double> rhokm, V2<double> w, V2<double> etadot, V1<double> t1_sd,
               V1<double> q1_sd, V2<double> tau_fd_x, V2<double> tau_fd_y, V2<double> f_ngstress, V1<double> zhnl,
               V1<double> shallowc, V1<double> cu_over_orog, V1<double> bl_type_1, V1<double> bl_type_2,
               V1<double> bl_type_3, V1<double> bl_type_4, V1<double> bl_type_5, V1<double> bl_type_6,
               V1<double> bl_type_7, V2<double> bl_w_var, V1<int> kent, V2<double> we_lim, V2<double> t_frac,
               V2<double> zrzi, V1<int> kent_dsc, V2<double> we_lim_dsc, V2<double> t_frac_dsc, V2<double> zrzi_dsc,
               V1<double> zhsc, V1<int> ntdsc, V1<int> nbdsc, V1<double> wstar, V1<double> wthvs, V1<double> uw0,
               V1<double> vw0, V2<double> rhcpt, V2<double> tgrad_bm, V2<double> mix_len_bm);

}  // namespace lfric::physics
