// pc2_checks_kernel_mod (lfric_atm), ported bit for bit. The column code is in pc2_checks_cell.hpp, shared by the host
// and the device runner (CUDA builds run the columns on the device unless LFRIC_PHYS_DEVICE=0).
#include "interfaces/physics_schemes_interface/kernel/pc2_checks.hpp"

#include <vector>

#include "support/column_chunks.hpp"
#include "science/physics_schemes/um/qsat_device.hpp"
#include "support/device_physics.hpp"
#include "support/fortran.hpp"
#include "support/kcap.hpp"
#include "interfaces/physics_schemes_interface/kernel/pc2_checks_cell.hpp"
#include "science/physics_schemes/um/modules/pc2_checks_options_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/qsat_data_real64_mod.hpp"

namespace lfric::physics {

void pc2_checks_code(int32_t nlayers, const double* mv_wth, const double* ml_wth, const double* mi_wth,
                     const double* ms_wth, const double* cfl_wth, const double* cff_wth, const double* bcf_wth,
                     const double* theta_wth, const double* exner_wth, const double* exner_w3,
                     double* dtheta_response_wth, double* dmv_response_wth, double* dmcl_response_wth,
                     double* dmci_response_wth, double* dms_response_wth, double* dcfl_response_wth,
                     double* dcff_response_wth, double* dbcf_response_wth, int32_t, int32_t, const int32_t* map_wth,
                     int32_t, int32_t, const int32_t* map_w3) {
  const Pc2ChecksCfg cfg =
      Pc2ChecksCfg::make(pc2_checks_options_mod::l_mr_physics, qsat_data_real64_mod::es_wat);
  std::vector<double> scratch(pc2_checks_scratch_doubles(nlayers));
  pc2_checks_cell(cfg, planet_constants_mod::kappa, planet_constants_mod::p_zero, scratch.data(), nlayers, mv_wth,
                  ml_wth, mi_wth, ms_wth, cfl_wth, cff_wth, bcf_wth, theta_wth, exner_wth, exner_w3,
                  dtheta_response_wth, dmv_response_wth, dmcl_response_wth, dmci_response_wth, dms_response_wth,
                  dcfl_response_wth, dcff_response_wth, dbcf_response_wth, map_wth, map_w3);
}

namespace pc2_checks_dev {

// One thread per column; the arrays are in managed memory. (In a named namespace: nvcc kernels take no types from
// an unnamed one.)
struct Pc2ChecksDevice {
  Pc2ChecksCfg cfg;
  double kappa, p_zero;
  int32_t nlayers, ndf_wth, ndf_w3, first;
  const double *mv, *ml, *mi, *ms, *cfl, *cff, *bcf, *theta, *exner, *exner3;
  double *dtheta, *dmv, *dmcl, *dmci, *dms, *dcfl, *dcff, *dbcf;
  const int32_t *map_wth, *map_w3;
  double* scratch;
  std::size_t stride;
  KOKKOS_INLINE_FUNCTION void operator()(const int i) const {
    const int32_t cell = first + i;
    pc2_checks_cell(cfg, kappa, p_zero, scratch + std::size_t(i) * stride, nlayers, mv, ml, mi, ms, cfl, cff, bcf,
                    theta, exner, exner3, dtheta, dmv, dmcl, dmci, dms, dcfl, dcff, dbcf,
                    map_wth + std::size_t(cell - 1) * ndf_wth, map_w3 + std::size_t(cell - 1) * ndf_w3);
  }
};

}  // namespace pc2_checks_dev

namespace {

void run_device(kcap::Record& r, const kcap::Context& ctx) {
  using pc2_checks_dev::Pc2ChecksDevice;
  (void)ctx;
  const int32_t first = r.i4s("kcap_loop_start"), last = r.i4s("kcap_loop_stop");
  if (last < first) return;
  Pc2ChecksDevice f;
  f.cfg = Pc2ChecksCfg::make(pc2_checks_options_mod::l_mr_physics, devphys::qsat_es_wat());
  f.kappa = planet_constants_mod::kappa;
  f.p_zero = planet_constants_mod::p_zero;
  f.nlayers = r.i4s("nlayers_mr");
  f.ndf_wth = r.i4s("ndf_wtheta");
  f.ndf_w3 = r.i4s("ndf_w3");
  f.first = first;
  int slot = 0;
  const auto in = [&](const char* name) { return devphys::mirror(r, name, slot++); };
  const auto mv = in("mr_data"), ml = in("mr_1_data"), mi = in("mr_2_data"), ms = in("mr_3_data"),
             cfl = in("liquid_fraction_data"), cff = in("frozen_fraction_data"), bcf = in("bulk_fraction_data"),
             theta = in("theta_data"), exner = in("exner_in_wth_data"), exner3 = in("exner_data"),
             dtheta = in("dtheta_pc2_inc_data"), dmv = in("dmv_pc2_inc_data"), dmcl = in("dmcl_pc2_inc_data"),
             dmci = in("dmci_pc2_inc_data"), dms = in("dms_pc2_inc_data"), dcfl = in("dcfl_pc2_inc_data"),
             dcff = in("dcff_pc2_inc_data"), dbcf = in("dbcf_pc2_inc_data"), map_wth = in("map_wtheta"),
             map_w3 = in("map_w3");
  f.mv = mv.ptr<double>(); f.ml = ml.ptr<double>(); f.mi = mi.ptr<double>(); f.ms = ms.ptr<double>();
  f.cfl = cfl.ptr<double>(); f.cff = cff.ptr<double>(); f.bcf = bcf.ptr<double>(); f.theta = theta.ptr<double>();
  f.exner = exner.ptr<double>(); f.exner3 = exner3.ptr<double>();
  f.dtheta = dtheta.ptr<double>(); f.dmv = dmv.ptr<double>(); f.dmcl = dmcl.ptr<double>(); f.dmci = dmci.ptr<double>();
  f.dms = dms.ptr<double>(); f.dcfl = dcfl.ptr<double>(); f.dcff = dcff.ptr<double>(); f.dbcf = dbcf.ptr<double>();
  f.map_wth = map_wth.ptr<int32_t>();
  f.map_w3 = map_w3.ptr<int32_t>();
  const int ncol = last - first + 1;
  f.stride = pc2_checks_scratch_doubles(f.nlayers);
  f.scratch = static_cast<double*>(devphys::scratch(slot, std::size_t(ncol) * f.stride * sizeof(double)));
  Kokkos::parallel_for("pc2_checks_device", Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace>(0, ncol), f);
  devphys::wait();
  for (const auto* m : {&dtheta, &dmv, &dmcl, &dmci, &dms, &dcfl, &dcff, &dbcf}) m->out();
  for (const auto* m : {&mv, &ml, &mi, &ms, &cfl, &cff, &bcf, &theta, &exner, &exner3}) m->done();
}

void run(kcap::Record& r, const kcap::Context& ctx) {
  planet_constants_mod::init(ctx.config);
  pc2_checks_options_mod::init(ctx.config);
  if (devphys::enabled()) {
    run_device(r, ctx);
    return;
  }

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
LFRIC_KCAP_DEVICE_KERNEL("pc2_checks");

}  // namespace lfric::physics
