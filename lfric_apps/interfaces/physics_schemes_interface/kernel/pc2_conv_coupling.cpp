// pc2_conv_coupling_kernel_mod (lfric_atm), ported bit for bit.
#include "interfaces/physics_schemes_interface/kernel/pc2_conv_coupling.hpp"

#include <vector>

#include "support/fortran.hpp"
#include "support/column_chunks.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/qsat_device.hpp"
#include "support/device_physics.hpp"
#include "interfaces/physics_schemes_interface/kernel/pc2_conv_coupling_cell.hpp"
#include "science/physics_schemes/um/modules/qsat_data_real64_mod.hpp"

namespace lfric::physics {

void pc2_conv_coupling_code(int32_t nlayers, int32_t seg_len, const double* theta_wth, const double* mv_wth,
                            const double* ml_wth, const double* cfl_wth, const double* cff_wth,
                            const double* bcf_wth, const double* exner_wth, const double* pressure_inc_env,
                            double* dt_conv_wth, double* dmv_conv_wth, double* dmcl_conv_wth,
                            double* dcfl_conv_wth, double* dcff_conv_wth, double* dbcf_conv_wth, double dt,
                            int32_t ndf_wth, int32_t, const int32_t* map_wth) {
  const Pc2ConvCouplingCfg cfg = Pc2ConvCouplingCfg::make(qsat_data_real64_mod::es_wat);
  std::vector<double> scratch(pc2_conv_coupling_scratch_doubles(seg_len));
  pc2_conv_coupling_cell(cfg, scratch.data(), nlayers, seg_len, theta_wth, mv_wth, ml_wth, cfl_wth, cff_wth, bcf_wth,
                         exner_wth, pressure_inc_env, dt_conv_wth, dmv_conv_wth, dmcl_conv_wth, dcfl_conv_wth,
                         dcff_conv_wth, dbcf_conv_wth, dt, ndf_wth, map_wth);
}

namespace pc2_conv_coupling_dev {

// One thread per column (a seg_len of 1); the arrays are in managed memory. (In a named namespace: nvcc kernels take no
// types from an unnamed one.)
struct Device {
  Pc2ConvCouplingCfg cfg;
  int32_t nlayers, ndf_wth;
  double dt;
  const double *theta, *mv, *ml, *cfl, *cff, *bcf, *exner, *pinc;
  double *dt_conv, *dmv, *dmcl, *dcfl, *dcff, *dbcf;
  const int32_t* map_wth;
  double* scratch;
  std::size_t stride;
  KOKKOS_INLINE_FUNCTION void operator()(const int c) const {
    pc2_conv_coupling_cell(cfg, scratch + std::size_t(c) * stride, nlayers, 1, theta, mv, ml, cfl, cff, bcf, exner, pinc,
                           dt_conv, dmv, dmcl, dcfl, dcff, dbcf, dt, ndf_wth, map_wth + std::size_t(c) * ndf_wth);
  }
};

}  // namespace pc2_conv_coupling_dev

namespace {

void run_device(kcap::Record& r, const Pc2ConvCouplingCfg& cfg) {
  using pc2_conv_coupling_dev::Device;
  const int ncol = r.i4s("ncell_2d_no_halos");
  if (ncol <= 0) return;
  Device f;
  f.cfg = cfg;
  f.nlayers = r.i4s("nlayers_theta_latest");
  f.ndf_wth = r.i4s("ndf_wtheta");
  f.dt = r.r8s("dt");
  int slot = 0;
  const auto in = [&](const char* name) { return devphys::mirror(r, name, slot++); };
  const auto theta = in("theta_latest_data"), mv = in("mr_data"), ml = in("mr_1_data"), cfl = in("liquid_fraction_data"),
             cff = in("frozen_fraction_data"), bcf = in("bulk_fraction_data"), exner = in("exner_wth_data"),
             pinc = in("pressure_inc_env_data"), dt_conv = in("dt_conv_data"), dmv = in("dmv_conv_data"),
             dmcl = in("dmcl_conv_data"), dcfl = in("dcfl_conv_data"), dcff = in("dcff_conv_data"),
             dbcf = in("dbcf_conv_data"), map = in("map_wtheta");
  f.theta = theta.ptr<double>(); f.mv = mv.ptr<double>(); f.ml = ml.ptr<double>(); f.cfl = cfl.ptr<double>();
  f.cff = cff.ptr<double>(); f.bcf = bcf.ptr<double>(); f.exner = exner.ptr<double>(); f.pinc = pinc.ptr<double>();
  f.dt_conv = dt_conv.ptr<double>(); f.dmv = dmv.ptr<double>(); f.dmcl = dmcl.ptr<double>();
  f.dcfl = dcfl.ptr<double>(); f.dcff = dcff.ptr<double>(); f.dbcf = dbcf.ptr<double>();
  f.map_wth = map.ptr<int32_t>();
  f.stride = pc2_conv_coupling_scratch_doubles(1);
  f.scratch = static_cast<double*>(devphys::scratch(slot, std::size_t(ncol) * f.stride * sizeof(double)));
  Kokkos::parallel_for("pc2_conv_coupling_device", Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace>(0, ncol), f);
  devphys::wait();
  for (const auto* m : {&dt_conv, &dmv, &dmcl, &dcfl, &dcff, &dbcf}) m->out();
  for (const auto* m : {&theta, &mv, &ml, &cfl, &cff, &bcf, &exner, &pinc}) m->done();
}

void run(kcap::Record& r, const kcap::Context& ctx) {
  planet_constants_mod::init(ctx.config);
  cloud_inputs_mod::init_pc2_conv(ctx.config);
  cloud_inputs_mod::init_pc2_homog_g_method(ctx.config);

  if (devphys::enabled()) {
    const Pc2ConvCouplingCfg cfg = Pc2ConvCouplingCfg::make(devphys::qsat_es_wat());
    if (cfg.hom.supported()) {
      run_device(r, cfg);
      return;
    }
  }

  // The columns are independent and the call tree writes no shared state, so the chunks of columns run in
  // parallel (support/column_chunks.hpp).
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
LFRIC_KCAP_DEVICE_KERNEL("pc2_conv_coupling");

}  // namespace lfric::physics
