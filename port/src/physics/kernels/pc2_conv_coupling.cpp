// pc2_conv_coupling_kernel_mod (lfric_atm), ported bit for bit.
#include "physics/kernels/pc2_conv_coupling.hpp"

#include <vector>

#include "physics/fortran.hpp"
#include "physics/column_chunks.hpp"
#include "physics/kcap.hpp"
#include "physics/um/modules/cloud_inputs_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/um/pc2_hom_conv.hpp"

namespace lfric::physics {

void pc2_conv_coupling_code(int32_t nlayers, int32_t seg_len, const double* theta_wth, const double* mv_wth,
                            const double* ml_wth, const double* cfl_wth, const double* cff_wth,
                            const double* bcf_wth, const double* exner_wth, const double* pressure_inc_env,
                            double* dt_conv_wth, double* dmv_conv_wth, double* dmcl_conv_wth,
                            double* dcfl_conv_wth, double* dcff_conv_wth, double* dbcf_conv_wth, double dt,
                            int32_t ndf_wth, int32_t, const int32_t* map_wth) {
  using cloud_inputs_mod::dbsdtbs_turb_0;
  using cloud_inputs_mod::l_pc2_homog_conv_pressure;
  using planet_constants_mod::kappa;
  using planet_constants_mod::p_zero;

  const int model_levels = nlayers;
  const size_t n = seg_len;
  // Fortran field(map_wth(1,i) + k) is field[map_wth[(i-1)*ndf] - 1 + k]
  auto m = [&](int i) { return map_wth[(i - 1) * ndf_wth] - 1; };

  std::vector<double> p_work(n), qv_work(n), qcl_work(n), bcf_work(n), cfl_work(n), cff_work(n), t_work(n),
      t_forcing(n), qv_forcing(n), cfl_forcing(n), p_forcing(n), qv_incr(n), qcl_incr(n), bcf_incr(n),
      cfl_incr(n), t_incr(n), zeros(n);

  for (int i = 1; i <= seg_len; ++i) zeros[i - 1] = 0.0;

  for (int k = 1; k <= model_levels - 1; ++k) {
    if (l_pc2_homog_conv_pressure) {
      for (int i = 1; i <= seg_len; ++i) {
        const int o = m(i) + k, x = i - 1;
        p_forcing[x] = pressure_inc_env[o];
        p_work[x] = p_zero * frpow(exner_wth[o], 1.0 / kappa) - p_forcing[x];

        t_forcing[x] = (theta_wth[o] + dt_conv_wth[o] / exner_wth[o]) * (exner_wth[o] - frpow(p_work[x] / p_zero, kappa));
        t_work[x] = theta_wth[o] * exner_wth[o] + dt_conv_wth[o] - t_forcing[x];

        qv_forcing[x] = 0.0;
        cfl_forcing[x] = 0.0;

        qv_work[x] = mv_wth[o] + dmv_conv_wth[o];

        qcl_work[x] = ml_wth[o] + dmcl_conv_wth[o];
        cfl_work[x] = cfl_wth[o] + dcfl_conv_wth[o];
        cff_work[x] = cff_wth[o] + dcff_conv_wth[o];
        bcf_work[x] = bcf_wth[o] + dbcf_conv_wth[o];

        t_incr[x] = 0.0;
        qv_incr[x] = 0.0;
        qcl_incr[x] = 0.0;
        cfl_incr[x] = 0.0;
        bcf_incr[x] = 0.0;
      }
    } else {
      for (int i = 1; i <= seg_len; ++i) {
        const int o = m(i) + k, x = i - 1;
        p_work[x] = p_zero * frpow(exner_wth[o], 1.0 / kappa);

        t_work[x] = theta_wth[o] * exner_wth[o];

        qv_work[x] = mv_wth[o];

        qcl_work[x] = ml_wth[o] + dmcl_conv_wth[o];
        cfl_work[x] = cfl_wth[o] + dcfl_conv_wth[o];
        cff_work[x] = cff_wth[o] + dcff_conv_wth[o];
        bcf_work[x] = bcf_wth[o] + dbcf_conv_wth[o];

        t_forcing[x] = dt_conv_wth[o];
        qv_forcing[x] = dmv_conv_wth[o];
        cfl_forcing[x] = dcfl_conv_wth[o];
        p_forcing[x] = 0.0;

        t_incr[x] = 0.0;
        qv_incr[x] = 0.0;
        qcl_incr[x] = 0.0;
        cfl_incr[x] = 0.0;
        bcf_incr[x] = 0.0;
      }
    }

    pc2_hom_conv(p_work.data(), dt, t_work.data(), qv_work.data(), qcl_work.data(), bcf_work.data(),
                 cfl_work.data(), cff_work.data(), t_forcing.data(), qv_forcing.data(), zeros.data(),
                 p_forcing.data(), cfl_forcing.data(), t_incr.data(), qv_incr.data(), qcl_incr.data(),
                 bcf_incr.data(), cfl_incr.data(), dbsdtbs_turb_0, 0.0, seg_len);

    // Recast back to LFRic space
    for (int i = 1; i <= seg_len; ++i) {
      const int o = m(i) + k, x = i - 1;
      dt_conv_wth[o] = dt_conv_wth[o] + t_incr[x];
      dmv_conv_wth[o] = dmv_conv_wth[o] + qv_incr[x];
      dmcl_conv_wth[o] = dmcl_conv_wth[o] + qcl_incr[x];
      dcfl_conv_wth[o] = dcfl_conv_wth[o] + cfl_incr[x];
      dbcf_conv_wth[o] = dbcf_conv_wth[o] + bcf_incr[x];
    }
  }

  // Set level 0 increment such that theta increment will equal level 1
  for (int i = 1; i <= seg_len; ++i) {
    const int o = m(i);
    dt_conv_wth[o + 0] = dt_conv_wth[o + 1] * exner_wth[o + 0] / exner_wth[o + 1];
    dmv_conv_wth[o + 0] = dmv_conv_wth[o + 1];
    dmcl_conv_wth[o + 0] = dmcl_conv_wth[o + 1];
    dcfl_conv_wth[o + 0] = dcfl_conv_wth[o + 1];
    dbcf_conv_wth[o + 0] = dbcf_conv_wth[o + 1];
  }
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  planet_constants_mod::init(ctx.config);
  cloud_inputs_mod::init_pc2_conv(ctx.config);
  cloud_inputs_mod::init_pc2_homog_g_method(ctx.config);

  // The columns are independent and the call tree writes no shared state, so the chunks of columns run in
  // parallel (physics/column_chunks.hpp).
  for_column_chunks("pc2_conv_coupling_chunks", r.i4s("ncell_2d_no_halos"), [&](const int first, const int n) {
    pc2_conv_coupling_code(r.i4s("nlayers_theta_latest"), n, r.r8("theta_latest_data"),
                           r.r8("mr_data"), r.r8("mr_1_data"), r.r8("liquid_fraction_data"),
                           r.r8("frozen_fraction_data"), r.r8("bulk_fraction_data"), r.r8("exner_wth_data"),
                           r.r8("pressure_inc_env_data"), r.r8("dt_conv_data"), r.r8("dmv_conv_data"),
                           r.r8("dmcl_conv_data"), r.r8("dcfl_conv_data"), r.r8("dcff_conv_data"),
                           r.r8("dbcf_conv_data"), r.r8s("dt"), r.i4s("ndf_wtheta"), r.i4s("undf_wtheta"),
                           r.i4("map_wtheta") + first * r.i4s("ndf_wtheta"));
  });
}

}  // namespace

LFRIC_KCAP_KERNEL("pc2_conv_coupling", run);

}  // namespace lfric::physics
