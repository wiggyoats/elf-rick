// bm_tau_kernel_mod: bimodal cloud time scales (decorrelation, homogenisation, phase relaxation).
#include "interfaces/physics_schemes_interface/kernel/bm_tau.hpp"

#include <limits>
#include <stdexcept>
#include <vector>

#include "support/fortran.hpp"
#include "support/column_chunks.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/bm_calc_tau.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

void bm_tau_code(int32_t nlayers, int32_t seg_len, const double* m_v, const double* theta_in_wth,
                 const double* exner_in_wth, const double* m_ci, const double* m_s, const double* ns_mphys,
                 const double* ni_mphys, const double* cf_ice, const double* wvar, const double* mix_len_bm,
                 const double* lmix_bl, const double* rho_in_wth, const double* wetrho_in_wth,
                 double* tau_dec_bm, double* tau_hom_bm, double* tau_mph_bm, int32_t ndf_wth, int32_t /*undf_wth*/,
                 const int32_t* map_wth) {
  const int bl_levels = nlsizes_namelist_mod::bl_levels;
  const bool entpar = cloud_inputs_mod::i_bm_ez_opt == cloud_inputs_mod::i_bm_ez_entpar;

  // Fortran field(map_wth(1,i) + k) is f[off(i) + k] with f = field - 1 shifted: f[map - 1 + k].
  auto off = [&](int i) { return map_wth[(i - 1) * ndf_wth] - 1; };

  const std::size_t n3 = std::size_t(seg_len) * nlayers;  // (seg_len,1,nlayers)
  std::vector<double> cff(n3), q(n3), theta(n3), qcf(n3), qcf2(n3), rho_dry_theta(n3), rho_wet_tq(n3),
      exner_theta_levels(n3), wvar_in(n3), mix_len_in(n3), tau_dec_out(n3), tau_hom_out(n3), tau_mph_out(n3);
  // Never set in the Fortran when not used; the reference build fills them with signalling NaN.
  const double snan = std::numeric_limits<double>::signaling_NaN();
  std::fill(mix_len_in.begin(), mix_len_in.end(), snan);
  std::fill(qcf2.begin(), qcf2.end(), snan);
  std::vector<double> elm_in(std::size_t(seg_len) * bl_levels, snan);
  const std::size_t n0 = std::size_t(seg_len) * (nlayers + 1);  // (seg_len,1,0:nlayers)
  std::vector<double> p_theta_levels(n0), icenumber(n0, snan), snownumber(n0, snan);

  auto ix = [seg_len](int i, int k) { return std::size_t(i - 1) + std::size_t(seg_len) * (k - 1); };

  for (int i = 1; i <= seg_len; ++i)
    for (int k = 1; k <= nlayers; ++k) qcf[ix(i, k)] = m_s[off(i) + k];
  if (mphys_inputs_mod::l_casim) {  // microphysics_casim
    for (int i = 1; i <= seg_len; ++i)
      for (int k = 1; k <= nlayers; ++k) {
        snownumber[std::size_t(i - 1) + std::size_t(seg_len) * k] = ns_mphys[off(i) + k];
        icenumber[std::size_t(i - 1) + std::size_t(seg_len) * k] = ni_mphys[off(i) + k];
        qcf2[ix(i, k)] = m_ci[off(i) + k];
      }
  }

  for (int i = 1; i <= seg_len; ++i)
    for (int k = 1; k <= nlayers; ++k) {
      theta[ix(i, k)] = theta_in_wth[off(i) + k];
      exner_theta_levels[ix(i, k)] = exner_in_wth[off(i) + k];
      q[ix(i, k)] = m_v[off(i) + k];
      cff[ix(i, k)] = cf_ice[off(i) + k];
      rho_dry_theta[ix(i, k)] = rho_in_wth[off(i) + k];
      rho_wet_tq[ix(i, k)] = wetrho_in_wth[off(i) + k];
      wvar_in[ix(i, k)] = wvar[off(i) + k];
    }
  if (entpar) {
    for (int i = 1; i <= seg_len; ++i)
      for (int k = 1; k <= nlayers; ++k) mix_len_in[ix(i, k)] = mix_len_bm[off(i) + k];
  } else {
    for (int i = 1; i <= seg_len; ++i)
      for (int k = 2; k <= bl_levels; ++k) elm_in[ix(i, k)] = lmix_bl[off(i) + k - 1];
  }

  const double kappa = planet_constants_mod::kappa, p_zero = planet_constants_mod::p_zero;
  for (int i = 1; i <= seg_len; ++i)
    for (int k = 0; k <= nlayers; ++k)
      p_theta_levels[std::size_t(i - 1) + std::size_t(seg_len) * k] =
          p_zero * frpow(exner_in_wth[off(i) + k], 1.0 / kappa);

  bm_calc_tau(seg_len, nlayers, q.data(), theta.data(), exner_theta_levels.data(), qcf.data(), bl_levels,
              cff.data(), p_theta_levels.data(), wvar_in.data(), elm_in.data(), mix_len_in.data(),
              rho_dry_theta.data(), rho_wet_tq.data(), icenumber.data(), snownumber.data(), tau_dec_out.data(),
              tau_hom_out.data(), tau_mph_out.data(), qcf2.data());

  for (int k = 1; k <= nlayers; ++k)
    for (int i = 1; i <= seg_len; ++i) {
      tau_dec_bm[off(i) + k] = tau_dec_out[ix(i, k)];
      tau_hom_bm[off(i) + k] = tau_hom_out[ix(i, k)];
      tau_mph_bm[off(i) + k] = tau_mph_out[ix(i, k)];
    }
  for (int i = 1; i <= seg_len; ++i) {
    tau_dec_bm[off(i) + 0] = tau_dec_bm[off(i) + 1];
    tau_hom_bm[off(i) + 0] = tau_hom_bm[off(i) + 1];
    tau_mph_bm[off(i) + 0] = tau_mph_bm[off(i) + 1];
  }
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  planet_constants_mod::init(ctx.config);
  mphys_inputs_mod::init(ctx.config);
  cloud_inputs_mod::init_bm_ez_opt(ctx.config);
  nlsizes_namelist_mod::init_bl_levels(ctx.config);
  gen_phys_inputs_mod::l_mr_physics = true;

  // The columns are independent and the call tree writes no shared state, so the chunks of columns run in
  // parallel (support/column_chunks.hpp).
  for_column_chunks("bm_tau_chunks", r.i4s("ncell_2d_no_halos"), [&](const int first, const int n) {
    bm_tau_code(r.i4s("nlayers_mr_n"), n, r.r8("mr_n_data"), r.r8("theta_data"),
                r.r8("exner_in_wth_data"), r.r8("mr_n_1_data"), r.r8("mr_n_2_data"), r.r8("ns_mphys_data"),
                r.r8("ni_mphys_data"), r.r8("cf_fro_data"), r.r8("wvar_data"), r.r8("mix_len_bm_data"),
                r.r8("lmix_bl_data"), r.r8("rho_in_wth_data"), r.r8("wetrho_in_wth_data"),
                r.r8("tau_dec_bm_data"), r.r8("tau_hom_bm_data"), r.r8("tau_mph_bm_data"),
                r.i4s("ndf_wtheta"), r.i4s("undf_wtheta"), r.i4("map_wtheta") + first * r.i4s("ndf_wtheta"));
  });
}

}  // namespace

LFRIC_KCAP_KERNEL("bm_tau", run);

}  // namespace lfric::physics
