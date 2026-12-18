// pc2_checks_kernel_mod (lfric_atm), ported bit for bit.
#include "physics/kernels/pc2_checks.hpp"

#include <vector>

#include "physics/fortran.hpp"
#include "physics/column_chunks.hpp"
#include "physics/kcap.hpp"
#include "physics/um/modules/pc2_checks_options_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/um/pc2_checks.hpp"

namespace lfric::physics {

void pc2_checks_code(int32_t nlayers, const double* mv_wth, const double* ml_wth, const double* mi_wth,
                     const double* ms_wth, const double* cfl_wth, const double* cff_wth, const double* bcf_wth,
                     const double* theta_wth, const double* exner_wth, const double* exner_w3,
                     double* dtheta_response_wth, double* dmv_response_wth, double* dmcl_response_wth,
                     double* dmci_response_wth, double* dms_response_wth, double* dcfl_response_wth,
                     double* dcff_response_wth, double* dbcf_response_wth, int32_t, int32_t, const int32_t* map_wth,
                     int32_t, int32_t, const int32_t* map_w3) {
  using planet_constants_mod::kappa;
  using planet_constants_mod::p_zero;

  // Fortran field(map(1) + k) is w[k] with w = field + map[0] - 1.
  const double* mv = mv_wth + map_wth[0] - 1;
  const double* ml = ml_wth + map_wth[0] - 1;
  const double* mi = mi_wth + map_wth[0] - 1;
  const double* ms = ms_wth + map_wth[0] - 1;
  const double* cfl = cfl_wth + map_wth[0] - 1;
  const double* cff = cff_wth + map_wth[0] - 1;
  const double* bcf = bcf_wth + map_wth[0] - 1;
  const double* theta = theta_wth + map_wth[0] - 1;
  const double* exner = exner_wth + map_wth[0] - 1;
  const double* exner3 = exner_w3 + map_w3[0] - 1;
  double* dtheta = dtheta_response_wth + map_wth[0] - 1;
  double* dmv = dmv_response_wth + map_wth[0] - 1;
  double* dmcl = dmcl_response_wth + map_wth[0] - 1;
  double* dmci = dmci_response_wth + map_wth[0] - 1;
  double* dms = dms_response_wth + map_wth[0] - 1;
  double* dcfl = dcfl_response_wth + map_wth[0] - 1;
  double* dcff = dcff_response_wth + map_wth[0] - 1;
  double* dbcf = dbcf_response_wth + map_wth[0] - 1;

  const int row_length = 1, rows = 1, model_levels = nlayers;
  // *_work(1,1,k) is work[k-1]
  std::vector<double> qv(nlayers), qcl(nlayers), qcf(nlayers), cfl_work(nlayers), cff_work(nlayers),
      bcf_work(nlayers), t_work(nlayers), theta_work(nlayers), qcf2(nlayers), p_theta_levels(nlayers),
      p_rho_levels(nlayers);

  for (int k = 1; k <= nlayers; ++k) {
    t_work[k - 1] = theta[k] * exner[k];
    p_theta_levels[k - 1] = p_zero * frpow(exner[k], 1.0 / kappa);
    p_rho_levels[k - 1] = p_zero * frpow(exner3[k - 1], 1.0 / kappa);
    qv[k - 1] = mv[k];
    qcl[k - 1] = ml[k];
    qcf[k - 1] = ms[k];
    qcf2[k - 1] = mi[k];
    bcf_work[k - 1] = bcf[k];
    cfl_work[k - 1] = cfl[k];
    cff_work[k - 1] = cff[k];
  }

  pc2_checks(p_theta_levels.data(), p_rho_levels.data(), t_work.data(), bcf_work.data(), cfl_work.data(),
             cff_work.data(), qv.data(), qcl.data(), qcf.data(), pc2_checks_options_mod::l_mr_physics, row_length,
             rows, model_levels, qcf2.data());

  for (int k = 1; k <= nlayers; ++k) {
    theta_work[k - 1] = t_work[k - 1] / exner[k];
    dtheta[k] = theta_work[k - 1] - theta[k];
    dmv[k] = qv[k - 1] - mv[k];
    dmcl[k] = qcl[k - 1] - ml[k];
    dmci[k] = qcf2[k - 1] - mi[k];
    dms[k] = qcf[k - 1] - ms[k];
    dcfl[k] = cfl_work[k - 1] - cfl[k];
    dcff[k] = cff_work[k - 1] - cff[k];
    dbcf[k] = bcf_work[k - 1] - bcf[k];
  }

  dtheta[0] = dtheta[1];
  dmv[0] = dmv[1];
  dmcl[0] = dmcl[1];
  dmci[0] = dmci[1];
  dms[0] = dms[1];
  dcfl[0] = dcfl[1];
  dcff[0] = dcff[1];
  dbcf[0] = dbcf[1];
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  planet_constants_mod::init(ctx.config);
  pc2_checks_options_mod::init(ctx.config);

  const int32_t ndf_wth = r.i4s("ndf_wtheta"), ndf_w3 = r.i4s("ndf_w3");
  // The cells are independent (each writes only its own column), so they run in parallel.
  host_parallel_for("pc2_checks_cells", r.i4s("kcap_loop_start"), r.i4s("kcap_loop_stop") + 1, [&](const int32_t cell) {
    pc2_checks_code(r.i4s("nlayers_mr"), r.r8("mr_data"), r.r8("mr_1_data"), r.r8("mr_2_data"), r.r8("mr_3_data"),
                    r.r8("liquid_fraction_data"), r.r8("frozen_fraction_data"), r.r8("bulk_fraction_data"),
                    r.r8("theta_data"), r.r8("exner_in_wth_data"), r.r8("exner_data"), r.r8("dtheta_pc2_inc_data"),
                    r.r8("dmv_pc2_inc_data"), r.r8("dmcl_pc2_inc_data"), r.r8("dmci_pc2_inc_data"),
                    r.r8("dms_pc2_inc_data"), r.r8("dcfl_pc2_inc_data"), r.r8("dcff_pc2_inc_data"),
                    r.r8("dbcf_pc2_inc_data"), ndf_wth, r.i4s("undf_wtheta"),
                    r.i4("map_wtheta") + (cell - 1) * ndf_wth, ndf_w3, r.i4s("undf_w3"),
                    r.i4("map_w3") + (cell - 1) * ndf_w3);
  });
}

}  // namespace

LFRIC_KCAP_KERNEL("pc2_checks", run);

}  // namespace lfric::physics
