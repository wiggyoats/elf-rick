// pc2_initiation_kernel_mod (lfric_atm), ported bit for bit.
#include "interfaces/physics_schemes_interface/kernel/pc2_initiation.hpp"

#include <cstdio>
#include <stdexcept>
#include <limits>
#include <memory>
#include <vector>

#include "support/fortran.hpp"
#include "support/column_chunks.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/extrusion_config_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/free_tracers_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/pc2_checks_options_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/pc2_initiation_ctl.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics {

void pc2_initiation_code(
    int32_t nlayers, int32_t seg_len, const double* mv_wth, const double* ml_wth, const double* mi_wth,
    const double* ms_wth, const double* cfl_wth, const double* cff_wth, const double* bcf_wth,
    const double* theta_wth, const double* exner_wth, const double* exner_w3, const double* dsldzm,
    const double* mix_len_bm, const double* wvar, const double* gradrinr, const double* zh, const double* zhsc,
    const double* inv_depth, const int32_t* bl_type_ind, const double* tau_dec_bm, const double* tau_hom_bm,
    const double* tau_mph_bm, const double* mv_n_wth, const double* ml_n_wth, const double* theta_n_wth,
    const double* exner_n_wth, const double* zlcl_mixed, const int32_t* cumulus, const double* height_wth,
    double* dtheta_inc_wth, double* dmv_inc_wth, double* dmcl_inc_wth, double* dmci_inc_wth, double* dms_inc_wth,
    double* dcfl_inc_wth, double* dcff_inc_wth, double* dbcf_inc_wth, double* sskew_bm, double* svar_bm,
    double* svar_tb, const double* rh_crit_wth, int32_t ndf_wth, int32_t /*undf_wth*/, const int32_t* map_wth,
    int32_t ndf_w3, int32_t /*undf_w3*/, const int32_t* map_w3, int32_t ndf_2d, int32_t /*undf_2d*/,
    const int32_t* map_2d, int32_t ndf_bl, int32_t /*undf_bl*/, const int32_t* map_bl) {
  using cloud_inputs_mod::i_bm_ez_entpar;
  using cloud_inputs_mod::i_bm_ez_opt;
  using extrusion_config_mod::planet_radius;
  using planet_constants_mod::kappa;
  using planet_constants_mod::lcrcp;
  using planet_constants_mod::p_zero;

  const int n = seg_len;
  const int nl = nlayers;
  // Fortran name(map_wth(1,i) + k) is name[W(i) + k]; map(1,i) is map[(i-1)*ndf].
  auto W = [&](int i) { return map_wth[(i - 1) * ndf_wth] - 1; };
  auto W3 = [&](int i) { return map_w3[(i - 1) * ndf_w3] - 1; };
  auto M2 = [&](int i) { return map_2d[(i - 1) * ndf_2d] - 1; };
  auto MB = [&](int i) { return map_bl[(i - 1) * ndf_bl] - 1; };
  // (i,1,k) arrays: element (i,k) at [(i-1) + n*(k-1)]
  auto ix = [n](int i, int k) { return std::size_t(i - 1) + std::size_t(n) * (k - 1); };
  const std::size_t n3 = std::size_t(n) * nl;
  const double snan = std::numeric_limits<double>::signaling_NaN();

  std::unique_ptr<bool[]> l_cumulus_store(new bool[n]);
  bool* l_cumulus = l_cumulus_store.get();
  std::vector<double> zlcl_mix(n), r_theta_levels(std::size_t(n) * (nl + 1));
  for (int i = 1; i <= n; ++i) {
    l_cumulus[i - 1] = (cumulus[M2(i)] == 1);
    zlcl_mix[i - 1] = zlcl_mixed[M2(i)];
    for (int k = 0; k <= nl; ++k)
      r_theta_levels[std::size_t(i - 1) + std::size_t(n) * k] = height_wth[W(i) + k] + planet_radius;
  }

  std::vector<double> zeros(n3), qv_work(n3), qcl_work(n3), qcf_work(n3), cfl_work(n3), cff_work(n3), bcf_work(n3),
      t_work(n3), theta_work(n3), rhts(n3), rhcpt(n3), tgrad_in(n3, snan), mix_len_in(n3, snan), tau_dec_in(n3),
      tau_hom_in(n3), tau_mph_in(n3), z_theta(n3), wvar_in(n3), gradrinr_in(n3), tlts(n3), qtts(n3), ptts(n3),
      qsl_tl(n3), p_theta_levels(n3), sskew_out(n3), svar_turb_out(n3), svar_bm_out(n3), qcf2_work(n3);
  std::vector<double> zh_in(n), zhsc_in(n), dzh_in(n), bl_type_7_in(n), p_star(n);
  std::vector<double> p_rho_levels(std::size_t(n) * (nl + 1), snan);

  for (int k = 1; k <= nl; ++k)
    for (int i = 1; i <= n; ++i) zeros[ix(i, k)] = 0.0;

  for (int i = 1; i <= n; ++i) {
    p_star[i - 1] = p_zero * frpow(exner_wth[W(i) + 0], 1.0 / kappa);
    for (int k = 1; k <= nl; ++k) {
      t_work[ix(i, k)] = theta_wth[W(i) + k] * exner_wth[W(i) + k];

      p_theta_levels[ix(i, k)] = p_zero * frpow(exner_wth[W(i) + k], 1.0 / kappa);

      p_rho_levels[ix(i, k)] = p_zero * frpow(exner_w3[W3(i) + k - 1], 1.0 / kappa);

      wvar_in[ix(i, k)] = wvar[W(i) + k];
      gradrinr_in[ix(i, k)] = gradrinr[W(i) + k];
      tau_dec_in[ix(i, k)] = tau_dec_bm[W(i) + k];
      tau_hom_in[ix(i, k)] = tau_hom_bm[W(i) + k];
      tau_mph_in[ix(i, k)] = tau_mph_bm[W(i) + k];
      z_theta[ix(i, k)] = height_wth[W(i) + k] - height_wth[W(i) + 0];

      qv_work[ix(i, k)] = mv_wth[W(i) + k];
      qcl_work[ix(i, k)] = ml_wth[W(i) + k];
      qcf_work[ix(i, k)] = ms_wth[W(i) + k];
      qcf2_work[ix(i, k)] = mi_wth[W(i) + k];

      rhcpt[ix(i, k)] = rh_crit_wth[W(i) + k];

      ptts[ix(i, k)] = p_zero * frpow(exner_n_wth[W(i) + k], 1.0 / kappa);

      const double t_n = theta_n_wth[W(i) + k] * exner_n_wth[W(i) + k];

      qtts[ix(i, k)] = mv_n_wth[W(i) + k] + ml_n_wth[W(i) + k];

      tlts[ix(i, k)] = t_n - (lcrcp * ml_n_wth[W(i) + k]);
    }
  }

  if (i_bm_ez_opt == i_bm_ez_entpar) {
    for (int i = 1; i <= n; ++i)
      for (int k = 1; k <= nl; ++k) mix_len_in[ix(i, k)] = mix_len_bm[W(i) + k];
  } else {
    for (int i = 1; i <= n; ++i)
      for (int k = 1; k <= nl; ++k) tgrad_in[ix(i, k)] = dsldzm[W(i) + k];
  }

  for (int i = 1; i <= n; ++i) {
    zh_in[i - 1] = zh[M2(i)];
    zhsc_in[i - 1] = zhsc[M2(i)];
    dzh_in[i - 1] = double(inv_depth[M2(i)]);
    bl_type_7_in[i - 1] = double(bl_type_ind[MB(i) + 6]);
  }

  qsat_wat_mix(qsl_tl.data(), tlts.data(), ptts.data(), int(n3));
  for (int k = 1; k <= nl; ++k)
    for (int i = 1; i <= n; ++i) rhts[ix(i, k)] = qtts[ix(i, k)] / qsl_tl[ix(i, k)];

  for (int i = 1; i <= n; ++i)
    for (int k = 1; k <= nl; ++k) {
      bcf_work[ix(i, k)] = bcf_wth[W(i) + k];
      cfl_work[ix(i, k)] = cfl_wth[W(i) + k];
      cff_work[ix(i, k)] = cff_wth[W(i) + k];
    }

  // t_incr, qv_incr, ... are set to zero and only used if calculate_increments (false)

  pc2_initiation_ctl(n, n, 1, zlcl_mix.data(), r_theta_levels.data(), gen_phys_inputs_mod::l_mr_physics,
                     free_tracers_inputs_mod::l_wtrac, t_work.data(), qv_work.data(), qcl_work.data(),
                     qcf_work.data(), qcf2_work.data(), bcf_work.data(), cfl_work.data(), cff_work.data(),
                     p_rho_levels.data(), p_theta_levels.data(), l_cumulus, rhcpt.data(), tgrad_in.data(),
                     wvar_in.data(), tau_dec_in.data(), tau_hom_in.data(), tau_mph_in.data(), z_theta.data(),
                     gradrinr_in.data(), mix_len_in.data(), zh_in.data(), zhsc_in.data(), dzh_in.data(),
                     bl_type_7_in.data(), false, sskew_out.data(), svar_turb_out.data(), svar_bm_out.data(), nl);
  (void)zeros;
  (void)rhts;

  for (int k = 1; k <= nl; ++k) {
    for (int i = 1; i <= n; ++i) {
      theta_work[ix(i, k)] = t_work[ix(i, k)] / exner_wth[W(i) + k];
      dtheta_inc_wth[W(i) + k] = theta_work[ix(i, k)] - theta_wth[W(i) + k];
      dmv_inc_wth[W(i) + k] = qv_work[ix(i, k)] - mv_wth[W(i) + k];
      dmcl_inc_wth[W(i) + k] = qcl_work[ix(i, k)] - ml_wth[W(i) + k];
      dmci_inc_wth[W(i) + k] = qcf2_work[ix(i, k)] - mi_wth[W(i) + k];
      dms_inc_wth[W(i) + k] = qcf_work[ix(i, k)] - ms_wth[W(i) + k];
      dcfl_inc_wth[W(i) + k] = cfl_work[ix(i, k)] - cfl_wth[W(i) + k];
      dcff_inc_wth[W(i) + k] = cff_work[ix(i, k)] - cff_wth[W(i) + k];
      dbcf_inc_wth[W(i) + k] = bcf_work[ix(i, k)] - bcf_wth[W(i) + k];
    }
  }
  if (sskew_bm) {
    for (int k = 1; k <= nl; ++k)
      for (int i = 1; i <= n; ++i) sskew_bm[W(i) + k] = sskew_out[ix(i, k)];
  }
  if (svar_bm) {
    for (int k = 1; k <= nl; ++k)
      for (int i = 1; i <= n; ++i) svar_bm[W(i) + k] = svar_bm_out[ix(i, k)];
  }
  if (svar_tb) {
    for (int k = 1; k <= nl; ++k)
      for (int i = 1; i <= n; ++i) svar_tb[W(i) + k] = svar_turb_out[ix(i, k)];
  }
  for (int i = 1; i <= n; ++i) {
    dtheta_inc_wth[W(i) + 0] = dtheta_inc_wth[W(i) + 1];
    dmv_inc_wth[W(i) + 0] = dmv_inc_wth[W(i) + 1];
    dmcl_inc_wth[W(i) + 0] = dmcl_inc_wth[W(i) + 1];
    dmci_inc_wth[W(i) + 0] = dmci_inc_wth[W(i) + 1];
    dms_inc_wth[W(i) + 0] = dms_inc_wth[W(i) + 1];
    dcfl_inc_wth[W(i) + 0] = dcfl_inc_wth[W(i) + 1];
    dcff_inc_wth[W(i) + 0] = dcff_inc_wth[W(i) + 1];
    dbcf_inc_wth[W(i) + 0] = dbcf_inc_wth[W(i) + 1];
  }
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  planet_constants_mod::init(ctx.config);
  pc2_checks_options_mod::init(ctx.config);
  cloud_inputs_mod::init_pc2_initiation(ctx.config);
  cloud_inputs_mod::init_precip_cloud(ctx.config);  // i_cld_vn (bm_cld needs it)
  extrusion_config_mod::init_planet_radius(ctx.config);
  gen_phys_inputs_mod::l_mr_physics = true;

  // A pointer field that was not requested points at empty_real_data (one element).
  auto opt = [&r](const char* name) { return r.get(name).count() > 1 ? r.r8(name) : nullptr; };

  // The columns are independent and the call tree writes no shared state, so the chunks of columns run in
  // parallel (support/column_chunks.hpp).
  for_column_chunks("pc2_initiation_chunks", r.i4s("ncell_2d_no_halos"), [&](const int first, const int n) {
    pc2_initiation_code(
        r.i4s("nlayers_mr"), n, r.r8("mr_data"), r.r8("mr_1_data"), r.r8("mr_2_data"),
        r.r8("mr_3_data"), r.r8("liquid_fraction_data"), r.r8("frozen_fraction_data"), r.r8("bulk_fraction_data"),
        r.r8("theta_data"), r.r8("exner_wth_data"), r.r8("exner_w3_data"), r.r8("dsldzm_data"),
        r.r8("mix_len_bm_data"), r.r8("wvar_data"), r.r8("gradrinr_data"), r.r8("zh_data"), r.r8("zhsc_data"),
        r.r8("inv_depth_data"), r.i4("bl_type_ind_data"), r.r8("tau_dec_bm_data"), r.r8("tau_hom_bm_data"),
        r.r8("tau_mph_bm_data"), r.r8("mr_n_data"), r.r8("mr_n_1_data"), r.r8("theta_n_data"),
        r.r8("exner_wth_n_data"), r.r8("zlcl_mixed_data"), r.i4("cumulus_data"), r.r8("height_wth_data"),
        r.r8("dtheta_pc2_inc_data"), r.r8("dmv_pc2_inc_data"), r.r8("dmcl_pc2_inc_data"), r.r8("dmci_pc2_inc_data"),
        r.r8("dms_pc2_inc_data"), r.r8("dcfl_pc2_inc_data"), r.r8("dcff_pc2_inc_data"), r.r8("dbcf_pc2_inc_data"),
        opt("sskew_bm_data"), opt("svar_bm_data"), opt("svar_tb_data"), r.r8("rh_crit_data"),
        r.i4s("ndf_wtheta"), r.i4s("undf_wtheta"), r.i4("map_wtheta") + first * r.i4s("ndf_wtheta"), r.i4s("ndf_w3"), r.i4s("undf_w3"),
        r.i4("map_w3") + first * r.i4s("ndf_w3"), r.i4s("ndf_ads1_zh"), r.i4s("undf_ads1_zh"), r.i4("map_ads1_zh") + first * r.i4s("ndf_ads1_zh"),
        r.i4s("ndf_ads9_bl_type_ind"), r.i4s("undf_ads9_bl_type_ind"), r.i4("map_ads9_bl_type_ind") + first * r.i4s("ndf_ads9_bl_type_ind"));
  });
}

}  // namespace

LFRIC_KCAP_KERNEL("pc2_initiation", run);

}  // namespace lfric::physics
