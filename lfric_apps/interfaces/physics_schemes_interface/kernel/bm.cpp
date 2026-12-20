// bm_kernel_mod: bimodal cloud scheme kernel (calls bm_ctl).
#include "interfaces/physics_schemes_interface/kernel/bm.hpp"

#include <limits>
#include <stdexcept>
#include <vector>

#include "support/fortran.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/bm_ctl.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"

namespace lfric::physics {

void bm_code(int32_t nlayers, int32_t seg_len, const double* theta_in_wth, const double* /*exner_in_w3*/,
             const double* exner_in_wth, const double* dsldzm, const double* mix_len_bm, const double* wvar,
             const double* tau_dec_bm, const double* tau_hom_bm, const double* tau_mph_bm, const double* height_wth,
             const double* gradrinr, const double* zh, const double* zhsc, const double* inv_depth,
             const int32_t* bl_type_ind, double* m_v, double* m_cl, const double* m_cf, double* cf_area,
             double* cf_ice, double* cf_liq, double* cf_bulk, double* theta_inc, double* sskew_bm, double* svar_bm,
             double* svar_tb, int32_t ndf_wth, int32_t, const int32_t* map_wth, int32_t, int32_t,
             const int32_t*, int32_t ndf_2d, int32_t, const int32_t* map_2d, int32_t ndf_bl, int32_t,
             const int32_t* map_bl) {
  using planet_constants_mod::cp;
  using planet_constants_mod::kappa;
  using planet_constants_mod::p_zero;
  const double lc = water_constants_mod::lc;
  const int n = seg_len;
  auto wth = [&](int i) { return map_wth[(i - 1) * ndf_wth]; };
  auto d2 = [&](int i) { return map_2d[(i - 1) * ndf_2d]; };
  auto bl = [&](int i) { return map_bl[(i - 1) * ndf_bl]; };
  // Fortran f(map_wth(1,i) + k) is f[wth(i) + k - 1]
  auto W = [&](int i, int k) { return std::size_t(wth(i) + k - 1); };
  auto ix = [n](int i, int k) { return std::size_t(i - 1) + std::size_t(n) * (k - 1); };

  const double snan = std::numeric_limits<double>::signaling_NaN();
  const std::size_t n3 = std::size_t(n) * nlayers;
  std::vector<double> cf_inout(n3), cfl_inout(n3), cff_inout(n3), qt(n3), qcl_out(n3), qcf_in(n3), tl(n3),
      tgrad_in(n3, snan), mix_len_in(n3, snan), tau_dec_in(n3), tau_hom_in(n3), tau_mph_in(n3), z_theta(n3),
      wvar_in(n3), gradrinr_in(n3), sskew_out(n3), svar_turb_out(n3), svar_bm_out(n3), p_theta_levels(n3),
      entzone(1);
  std::vector<double> zh_in(n), zhsc_in(n), dzh_in(n), bl_type_7_in(n), dmv1(n);

  for (int i = 1; i <= n; ++i)
    for (int k = 1; k <= nlayers; ++k) {
      tl[ix(i, k)] = (theta_in_wth[W(i, k)] * exner_in_wth[W(i, k)]) - (lc * m_cl[W(i, k)]) / cp;
      qt[ix(i, k)] = m_v[W(i, k)] + m_cl[W(i, k)];
      qcf_in[ix(i, k)] = m_cf[W(i, k)];
      cf_inout[ix(i, k)] = cf_bulk[W(i, k)];
      cff_inout[ix(i, k)] = cf_ice[W(i, k)];
      cfl_inout[ix(i, k)] = cf_liq[W(i, k)];
      tau_dec_in[ix(i, k)] = tau_dec_bm[W(i, k)];
      tau_hom_in[ix(i, k)] = tau_hom_bm[W(i, k)];
      tau_mph_in[ix(i, k)] = tau_mph_bm[W(i, k)];
      z_theta[ix(i, k)] = height_wth[W(i, k)] - height_wth[W(i, 0)];
      wvar_in[ix(i, k)] = wvar[W(i, k)];
      gradrinr_in[ix(i, k)] = gradrinr[W(i, k)];
    }
  if (cloud_inputs_mod::i_bm_ez_opt == cloud_inputs_mod::i_bm_ez_entpar) {
    for (int i = 1; i <= n; ++i)
      for (int k = 1; k <= nlayers; ++k) mix_len_in[ix(i, k)] = mix_len_bm[W(i, k)];
  } else {
    for (int i = 1; i <= n; ++i)
      for (int k = 1; k <= nlayers; ++k) tgrad_in[ix(i, k)] = dsldzm[W(i, k)];
  }
  for (int i = 1; i <= n; ++i) {
    zh_in[i - 1] = zh[d2(i) - 1];
    zhsc_in[i - 1] = zhsc[d2(i) - 1];
    dzh_in[i - 1] = inv_depth[d2(i) - 1];
    bl_type_7_in[i - 1] = bl_type_ind[bl(i) + 6 - 1];
  }
  for (int i = 1; i <= n; ++i)
    for (int k = 1; k <= nlayers; ++k)
      p_theta_levels[ix(i, k)] = p_zero * frpow(exner_in_wth[W(i, k)], 1.0 / kappa);

  bm_ctl(n, p_theta_levels.data(), tgrad_in.data(), wvar_in.data(), tau_dec_in.data(), tau_hom_in.data(),
         tau_mph_in.data(), z_theta.data(), gradrinr_in.data(), mix_len_in.data(), zh_in.data(), zhsc_in.data(),
         dzh_in.data(), bl_type_7_in.data(), nlayers, gen_phys_inputs_mod::l_mr_physics, tl.data(),
         cf_inout.data(), qt.data(), qcf_in.data(), qcl_out.data(), cfl_inout.data(), cff_inout.data(),
         sskew_out.data(), svar_turb_out.data(), svar_bm_out.data(), entzone.data(), false);

  for (int i = 1; i <= n; ++i) dmv1[i - 1] = m_v[W(i, 1)];
  for (int k = 1; k <= nlayers; ++k)
    for (int i = 1; i <= n; ++i) {
      theta_inc[W(i, k)] = tl[ix(i, k)] / exner_in_wth[W(i, k)] - theta_in_wth[W(i, k)];
      m_v[W(i, k)] = qt[ix(i, k)];
      m_cl[W(i, k)] = qcl_out[ix(i, k)];
      cf_bulk[W(i, k)] = cf_inout[ix(i, k)];
      cf_liq[W(i, k)] = cfl_inout[ix(i, k)];
      cf_ice[W(i, k)] = cff_inout[ix(i, k)];
      cf_area[W(i, k)] = cf_inout[ix(i, k)];
    }
  if (sskew_bm)
    for (int k = 1; k <= nlayers; ++k)
      for (int i = 1; i <= n; ++i) sskew_bm[W(i, k)] = sskew_out[ix(i, k)];
  if (svar_bm)
    for (int k = 1; k <= nlayers; ++k)
      for (int i = 1; i <= n; ++i) svar_bm[W(i, k)] = svar_bm_out[ix(i, k)];
  if (svar_tb)
    for (int k = 1; k <= nlayers; ++k)
      for (int i = 1; i <= n; ++i) svar_tb[W(i, k)] = svar_turb_out[ix(i, k)];
  for (int i = 1; i <= n; ++i) {
    theta_inc[W(i, 0)] = theta_inc[W(i, 1)];
    m_v[W(i, 0)] = m_v[W(i, 0)] + m_v[W(i, 1)] - dmv1[i - 1];
    m_cl[W(i, 0)] = m_cl[W(i, 1)];
    cf_bulk[W(i, 0)] = cf_bulk[W(i, 1)];
    cf_liq[W(i, 0)] = cf_liq[W(i, 1)];
    cf_ice[W(i, 0)] = cf_ice[W(i, 1)];
    cf_area[W(i, 0)] = cf_area[W(i, 1)];
  }
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  const auto& c = ctx.config;
  planet_constants_mod::init(c);
  mphys_inputs_mod::init(c);
  cloud_inputs_mod::init_precip_cloud(c);
  cloud_inputs_mod::init_pc2_initiation(c);
  nlsizes_namelist_mod::init_bl_levels(c);
  gen_phys_inputs_mod::l_mr_physics = true;
  if (mphys_inputs_mod::l_casim) mphys_inputs_mod::l_mcr_qcf2 = true;

  auto opt = [&](const char* nm) -> double* { return r.get(nm).count() > 1 ? r.r8(nm) : nullptr; };
  bm_code(r.i4s("nlayers_theta"), r.i4s("ncell_2d_no_halos"), r.r8("theta_data"), r.r8("exner_data"),
          r.r8("exner_wth_data"), r.r8("dsldzm_data"), r.r8("mix_len_bm_data"), r.r8("wvar_data"),
          r.r8("tau_dec_bm_data"), r.r8("tau_hom_bm_data"), r.r8("tau_mph_bm_data"), r.r8("height_wth_data"),
          r.r8("gradrinr_data"), r.r8("zh_data"), r.r8("zhsc_data"), r.r8("inv_depth_data"),
          r.i4("bl_type_ind_data"), r.r8("mr_data"), r.r8("mr_1_data"), r.r8("mr_ice_data"), r.r8("cf_area_data"),
          r.r8("cf_fro_data"), r.r8("cf_liq_data"), r.r8("cf_bulk_data"), r.r8("theta_inc_data"),
          opt("sskew_bm_data"), opt("svar_bm_data"), opt("svar_tb_data"), r.i4s("ndf_wtheta"),
          r.i4s("undf_wtheta"), r.i4("map_wtheta"), r.i4s("ndf_w3"), r.i4s("undf_w3"), r.i4("map_w3"),
          r.i4s("ndf_ads1_zh"), r.i4s("undf_ads1_zh"), r.i4("map_ads1_zh"), r.i4s("ndf_ads9_bl_type_ind"),
          r.i4s("undf_ads9_bl_type_ind"), r.i4("map_ads9_bl_type_ind"));
}

}  // namespace

LFRIC_KCAP_KERNEL("bm", run);

}  // namespace lfric::physics
