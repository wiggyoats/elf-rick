// pc2_homogeneous_kernel_mod (lfric_atm), ported bit for bit.
#include "interfaces/physics_schemes_interface/kernel/pc2_homogeneous.hpp"

#include <vector>

#include "support/fortran.hpp"
#include "support/column_chunks.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/pc2_homog_plus_turb.hpp"

namespace lfric::physics {

void pc2_homogeneous_code(int32_t nlayers, const double* mv_wth, const double* ml_wth, const double* cfl_wth,
                          const double* cff_wth, const double* bcf_wth, const double* theta_wth,
                          const double* exner_wth, const double* exner_earlier_wth,
                          const double* dtheta_forcing_wth, const double* dqv_forcing_wth,
                          const double* dqcl_forcing_wth, double* dtheta_inc_wth, double* dqv_inc_wth,
                          double* dqcl_inc_wth, double* dcfl_inc_wth, double* dbcf_inc_wth, double dt, int32_t,
                          int32_t, const int32_t* map_wth) {
  using planet_constants_mod::kappa;
  using planet_constants_mod::p_zero;

  // Fortran field(map(1) + k) is f[k] with f = field + map[0] - 1.
  const int32_t o = map_wth[0] - 1;
  const double* mv = mv_wth + o;
  const double* ml = ml_wth + o;
  const double* cfl = cfl_wth + o;
  const double* cff = cff_wth + o;
  const double* bcf = bcf_wth + o;
  const double* theta = theta_wth + o;
  const double* exner = exner_wth + o;
  const double* exner_earlier = exner_earlier_wth + o;
  const double* dtheta_forcing = dtheta_forcing_wth + o;
  const double* dqv_forcing = dqv_forcing_wth + o;
  const double* dqcl_forcing = dqcl_forcing_wth + o;
  double* dtheta_inc = dtheta_inc_wth + o;
  double* dqv_inc = dqv_inc_wth + o;
  double* dqcl_inc = dqcl_inc_wth + o;
  double* dcfl_inc = dcfl_inc_wth + o;
  double* dbcf_inc = dbcf_inc_wth + o;

  const int model_levels = nlayers;
  // *_work(1,1,k) is work[k-1]
  std::vector<double> qv_work(model_levels), qcl_work(model_levels), cfl_work(model_levels), cff_work(model_levels),
      bcf_work(model_levels), t_work(model_levels), theta_work(model_levels), pressure(model_levels),
      dtdt(model_levels), dqdt(model_levels), dldt(model_levels), dpdt(model_levels), t_earlier(model_levels),
      p_earlier(model_levels);

  constexpr double zero = 0.0;

  for (int k = 1; k <= model_levels; ++k) {
    const int kk = k - 1;
    t_earlier[kk] = theta[k] * exner_earlier[k];

    t_work[kk] = (theta[k] + dtheta_forcing[k]) * exner[k];
    dtdt[kk] = t_work[kk] - t_earlier[kk];

    t_work[kk] = theta[k] * exner[k];

    p_earlier[kk] = p_zero * frpow(exner_earlier[k], 1.0 / kappa);
    pressure[kk] = p_zero * frpow(exner[k], 1.0 / kappa);
    dpdt[kk] = pressure[kk] - p_earlier[kk];

    dqdt[kk] = dqv_forcing[k];
    dldt[kk] = dqcl_forcing[k];

    qv_work[kk] = mv[k];
    qcl_work[kk] = ml[k];

    cfl_work[kk] = cfl[k];
    cff_work[kk] = cff[k];
    bcf_work[kk] = bcf[k];
  }

  pc2_homog_plus_turb(pressure.data(), model_levels, dt, t_work.data(), bcf_work.data(), cfl_work.data(),
                      cff_work.data(), qv_work.data(), qcl_work.data(), dtdt.data(), dqdt.data(), dldt.data(),
                      dpdt.data(), zero, zero, gen_phys_inputs_mod::l_mr_physics);

  for (int k = 1; k <= model_levels; ++k) {
    const int kk = k - 1;
    theta_work[kk] = t_work[kk] / exner[k];

    dtheta_inc[k] = (theta_work[kk] - theta[k]) - (dtdt[kk] / exner[k]);
    dqv_inc[k] = (qv_work[kk] - mv[k]) - dqdt[kk];
    dqcl_inc[k] = (qcl_work[kk] - ml[k]) - dldt[kk];
    dcfl_inc[k] = cfl_work[kk] - cfl[k];
    dbcf_inc[k] = bcf_work[kk] - bcf[k];
  }

  dtheta_inc[0] = dtheta_inc[1];
  dqv_inc[0] = dqv_inc[1];
  dqcl_inc[0] = dqcl_inc[1];
  dcfl_inc[0] = dcfl_inc[1];
  dbcf_inc[0] = dbcf_inc[1];
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  planet_constants_mod::init(ctx.config);
  cloud_inputs_mod::init_pc2_homog_g_method(ctx.config);

  // The two call sites record the same arguments under different names:
  // take them by position (see the .args files).
  auto name = [&](int i) { return ctx.args.at(i).name; };
  const int32_t ndf_wth = r.i4s(name(18));
  // The cells are independent (each writes only its own column), so they run in parallel.
  host_parallel_for("pc2_homogeneous_cells", r.i4s("kcap_loop_start"), r.i4s("kcap_loop_stop") + 1, [&](const int32_t cell) {
    pc2_homogeneous_code(r.i4s(name(0)), r.r8(name(1)), r.r8(name(2)), r.r8(name(3)), r.r8(name(4)), r.r8(name(5)),
                         r.r8(name(6)), r.r8(name(7)), r.r8(name(8)), r.r8(name(9)), r.r8(name(10)),
                         r.r8(name(11)), r.r8(name(12)), r.r8(name(13)), r.r8(name(14)), r.r8(name(15)),
                         r.r8(name(16)), r.r8s(name(17)), ndf_wth, r.i4s(name(19)),
                         r.i4(name(20)) + (cell - 1) * ndf_wth);
  });
}

}  // namespace

LFRIC_KCAP_KERNEL("pc2_homogeneous", run);

}  // namespace lfric::physics
