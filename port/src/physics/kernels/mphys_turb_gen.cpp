// mphys_turb_gen_kernel_mod (lfric_atm), ported bit for bit.
//
// Fortran oddity reproduced here: the kernel's local arrays are dimensioned
// (seg_len,1,nlayers) / (seg_len,1,0:nlayers) but mphys_turb_gen_mixed_phase
// takes them as explicit-shape (1,1,k) arrays (tdims has row_length = 1 at
// this point, there is no um_sizes_init(ncells) around the kernel). By
// sequence association the UM routine therefore treats the first model_levels
// elements of the flat arrays as one column, mixing the seg_len columns, and
// the flat element 0..seg_len-1 of the 0:nlayers arrays (level 0, never set by
// the kernel) are uninitialised (signalling NaN) but are read at k = 1..seg_len-1.
// The local arrays are therefore modelled here as flat vectors.
#include "physics/kernels/mphys_turb_gen.hpp"

#include <limits>
#include <stdexcept>
#include <vector>

#include "physics/fortran.hpp"
#include "physics/kcap.hpp"
#include "physics/um/mphys_turb_gen_mixed_phase.hpp"
#include "physics/um/modules/mphys_inputs_mod.hpp"
#include "physics/um/modules/nlsizes_namelist_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

void mphys_turb_gen_code(int32_t nlayers, int32_t seg_len, const double* theta, const double* mr_v,
                         const double* mr_cl, const double* mr_ci, const double* mr_s, const double* ns_mphys,
                         const double* ni_mphys, const double* cfl, const double* cff, const double* bcf,
                         const double* exner, const double* rho, const double* wvar, const double* dz_in_wth,
                         double* dtheta, double* dmr_v, double* dmr_cl, double* dmr_ci, double* dmr_s,
                         double* dcfl, double* dcff, double* dbcf, int32_t ndf_wth, int32_t, const int32_t* map_wth) {
  using namespace planet_constants_mod;
  (void)mr_ci; (void)ns_mphys; (void)ni_mphys; (void)dmr_ci;
  const double snan = std::numeric_limits<double>::signaling_NaN();

  const std::size_t n1 = std::size_t(seg_len) * nlayers;        // (seg_len,1,nlayers)
  const std::size_t n0 = std::size_t(seg_len) * (nlayers + 1);  // (seg_len,1,0:nlayers)
  std::vector<double> q_work(n1, snan), qcl_work(n1, snan), qcf_work(n1, snan), t_work(n1, snan),
      cff_work(n1, snan), cfl_work(n1, snan), cf_work(n1, snan), bl_w_var(n1, snan), rhodz_dry(n1, snan),
      rhodz_moist(n1, snan), deltaz(n1, snan), t_inc(n1, snan), dqcl_mp(n1, snan), qcl_mpt(n1, snan),
      tau_d(n1, snan), inv_prt(n1, snan), disprate(n1, snan), inv_mt(n1, snan), si_avg(n1, snan),
      dcfl_mp(n1, snan), sigma2_s(n1, snan);
  std::vector<double> q_n(n0, snan), cfl_n(n0, snan), cf_n(n0, snan), press_wth(n0, snan), q_inc(n0, snan),
      qcl_inc(n0, snan), cfl_inc(n0, snan), cf_inc(n0, snan);

  // (i,1,k) with k from 1 / from 0
  auto i1 = [&](int i, int k) { return std::size_t(i - 1) + std::size_t(seg_len) * (k - 1); };
  auto i0 = [&](int i, int k) { return std::size_t(i - 1) + std::size_t(seg_len) * k; };
  auto m = [&](int i) { return map_wth[(i - 1) * ndf_wth]; };  // map_wth(1,i)

  if (mphys_inputs_mod::l_casim) throw std::runtime_error("mphys_turb_gen: microphysics_casim not ported");

  for (int i = 1; i <= seg_len; ++i)
    for (int k = 1; k <= nlayers; ++k)
      qcf_work[i1(i, k)] = mr_s[m(i) + k - 1] + dmr_s[m(i) + k - 1];

  for (int i = 1; i <= seg_len; ++i) {
    for (int k = 1; k <= nlayers; ++k) {
      const int d = m(i) + k - 1;
      q_n[i0(i, k)] = mr_v[d];
      cfl_n[i0(i, k)] = cfl[d];
      cf_n[i0(i, k)] = bcf[d];

      press_wth[i0(i, k)] = p_zero * frpow(exner[d], 1.0 / kappa);
      rhodz_dry[i1(i, k)] = rho[d];

      t_work[i1(i, k)] = (theta[d] + dtheta[d]) * exner[d];
      q_work[i1(i, k)] = mr_v[d] + dmr_v[d];
      qcl_work[i1(i, k)] = mr_cl[d] + dmr_cl[d];
      cff_work[i1(i, k)] = cff[d] + dcff[d];
      cfl_work[i1(i, k)] = cfl[d] + dcfl[d];
      cf_work[i1(i, k)] = bcf[d] + dbcf[d];

      t_inc[i1(i, k)] = dtheta[d] * exner[d];
      q_inc[i0(i, k)] = dmr_v[d];
      qcl_inc[i0(i, k)] = dmr_cl[d];
      cfl_inc[i0(i, k)] = dcfl[d];
      cf_inc[i0(i, k)] = dbcf[d];

      bl_w_var[i1(i, k)] = wvar[d];
      deltaz[i1(i, k)] = dz_in_wth[d];
    }
  }

  for (int i = 1; i <= seg_len; ++i) deltaz[i1(i, 1)] = deltaz[i1(i, 1)] + dz_in_wth[m(i) - 1];

  for (std::size_t n = 0; n < n1; ++n) rhodz_dry[n] = rhodz_dry[n] * deltaz[n];

  mphys_turb_gen_mixed_phase(q_work.data(), t_work.data(), qcl_work.data(), qcf_work.data(), q_inc.data(),
                             qcl_inc.data(), cfl_inc.data(), cf_inc.data(), t_inc.data(), dqcl_mp.data(),
                             nlsizes_namelist_mod::bl_levels, bl_w_var.data(), cff_work.data(), cfl_work.data(),
                             cf_work.data(), q_n.data(), cfl_n.data(), cf_n.data(), press_wth.data(),
                             rhodz_dry.data(), rhodz_moist.data(), deltaz.data(), qcl_mpt.data(), tau_d.data(),
                             inv_prt.data(), disprate.data(), inv_mt.data(), si_avg.data(), dcfl_mp.data(),
                             sigma2_s.data(), nlayers);

  for (int i = 1; i <= seg_len; ++i) {
    for (int k = 1; k <= nlayers; ++k) {
      const int d = m(i) + k - 1;
      dtheta[d] = t_inc[i1(i, k)] / exner[d];
      dmr_v[d] = q_inc[i0(i, k)];
      dmr_cl[d] = qcl_inc[i0(i, k)];
      dcfl[d] = cfl_inc[i0(i, k)];
      dbcf[d] = cf_inc[i0(i, k)];
    }
    dtheta[m(i) - 1] = dtheta[m(i)];
    dmr_v[m(i) - 1] = dmr_v[m(i)];
    dmr_cl[m(i) - 1] = dmr_cl[m(i)];
    dbcf[m(i) - 1] = dbcf[m(i)];
    dcfl[m(i) - 1] = dcfl[m(i)];
  }
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  planet_constants_mod::init(ctx.config);
  mphys_inputs_mod::init(ctx.config);
  nlsizes_namelist_mod::init_bl_levels(ctx.config);

  mphys_turb_gen_code(r.i4s("nlayers_theta"), r.i4s("ncell_2d_no_halos"), r.r8("theta_data"), r.r8("mr_n_data"),
                      r.r8("mr_n_1_data"), r.r8("mr_n_2_data"), r.r8("mr_n_3_data"), r.r8("ns_mphys_data"),
                      r.r8("ni_mphys_data"), r.r8("cfl_in_data"), r.r8("cff_in_data"), r.r8("bcf_in_data"),
                      r.r8("exner_in_wth_data"), r.r8("rho_in_wth_data"), r.r8("wvar_data"),
                      r.r8("dz_in_wth_data"), r.r8("dtheta_mphys_data"), r.r8("dmr_mphys_data"),
                      r.r8("dmr_mphys_1_data"), r.r8("dmr_mphys_2_data"), r.r8("dmr_mphys_3_data"),
                      r.r8("dcfl_mphys_data"), r.r8("dcff_mphys_data"), r.r8("dbcf_mphys_data"),
                      r.i4s("ndf_wtheta"), r.i4s("undf_wtheta"), r.i4("map_wtheta"));
}

}  // namespace

LFRIC_KCAP_KERNEL("mphys_turb_gen", run);

}  // namespace lfric::physics
