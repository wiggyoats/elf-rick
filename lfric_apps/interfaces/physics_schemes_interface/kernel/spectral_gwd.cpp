// spectral_gwd_kernel_mod: USSP spectral gravity-wave drag, ported from spectral_gwd_kernel_mod.f90
#include "interfaces/physics_schemes_interface/kernel/spectral_gwd.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <vector>

#include "support/column_chunks.hpp"
#include "support/fortran.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/gw_ussp_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/um/modules/g_wave_input_mod.hpp"
#include "science/physics_schemes/um/modules/gw_ussp_params_mod.hpp"
#include "science/physics_schemes/um/modules/level_heights_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"
#ifdef KOKKOS_ENABLE_CUDA
#include "support/device_run.hpp"
#include "interfaces/physics_schemes_interface/kernel/spectral_gwd_device_gen.hpp"
#endif

namespace lfric::physics {

namespace {
bool ussp_heating = false;  // spectral_gwd_config_mod
}

void spectral_gwd_code(int32_t nlayers, int32_t seg_len, double* du_spectral_gwd, double* dv_spectral_gwd,
                       double* dtemp_spectral_gwd, const double* u_in_w3, const double* v_in_w3,
                       const double* wetrho_in_w3, const double* exner_in_wth, const double* theta_in_wth,
                       const double* height_w3, const double* height_wth, const double* totalppn_2d,
                       const double* latitude, double* tau_east_spectral_gwd, double* tau_south_spectral_gwd,
                       double* tau_west_spectral_gwd, double* tau_north_spectral_gwd, int32_t ndf_w3,
                       int32_t /*undf_w3*/, const int32_t* map_w3, int32_t ndf_wth, int32_t /*undf_wth*/,
                       const int32_t* map_wth, int32_t ndf_2d, int32_t /*undf_2d*/, const int32_t* map_2d) {
  using planet_constants_mod::kappa;
  using planet_constants_mod::p_zero;
  using planet_constants_mod::planet_radius;
  const double timestep = timestep_mod::timestep;
  // Fortran 2-D map(ndf, seg_len): map(1, i)
  auto mw3 = [&](int i) { return map_w3[std::size_t(i - 1) * ndf_w3]; };
  auto mwth = [&](int i) { return map_wth[std::size_t(i - 1) * ndf_wth]; };
  auto m2d = [&](int i) { return map_2d[std::size_t(i - 1) * ndf_2d]; };

  const std::size_t n2 = std::size_t(seg_len), n3 = n2 * nlayers, nt = n2 * (nlayers + 1);
  // (seg_len,1,0:nlayers) and (seg_len,1,nlayers) arrays; index (i,k) -> (i-1) + (k-k0)*seg_len
  std::vector<double> p_theta_levels(nt), r_theta_levels(nt);
  std::vector<double> totalppn(n2), sin_theta_latitude(n2);
  std::vector<double> u_on_p(n3), v_on_p(n3), theta(n3), dtemp_on_t(n3), wetrho_rsq(n3), r_rho_levels(n3),
      du_on_p(n3), dv_on_p(n3);
  auto L = [&](int i, int k) { return std::size_t(i - 1) + std::size_t(k - 1) * seg_len; };   // k = 1..nlayers
  auto T = [&](int i, int k) { return std::size_t(i - 1) + std::size_t(k) * seg_len; };       // k = 0..nlayers

  const bool eon = tau_east_spectral_gwd != nullptr, son = tau_south_spectral_gwd != nullptr,
             won = tau_west_spectral_gwd != nullptr, non = tau_north_spectral_gwd != nullptr;
  std::vector<double> gwspec_eflux(eon ? n3 : 1), gwspec_sflux(son ? n3 : 1), gwspec_wflux(won ? n3 : 1),
      gwspec_nflux(non ? n3 : 1);
  double gwspec_ewacc[1] = {0.0}, gwspec_nsacc[1] = {0.0};

  for (int k = 1; k <= nlayers; ++k)
    for (int i = 1; i <= seg_len; ++i) {
      dtemp_on_t[L(i, k)] = 0.0;
      du_on_p[L(i, k)] = 0.0;
      dv_on_p[L(i, k)] = 0.0;
    }
  for (int i = 1; i <= seg_len; ++i) {
    for (int k = 0; k <= nlayers - 1; ++k)
      p_theta_levels[T(i, k)] = p_zero * frpow(exner_in_wth[mwth(i) + k - 1], 1.0 / kappa);
    p_theta_levels[T(i, nlayers)] = 0.0;
  }
  for (int i = 1; i <= seg_len; ++i) {
    r_theta_levels[T(i, 0)] = height_wth[mwth(i) + 0 - 1] + planet_radius;
    for (int k = 1; k <= nlayers; ++k) {
      r_theta_levels[T(i, k)] = height_wth[mwth(i) + k - 1] + planet_radius;
      u_on_p[L(i, k)] = u_in_w3[mw3(i) + k - 1 - 1];
      v_on_p[L(i, k)] = v_in_w3[mw3(i) + k - 1 - 1];
      theta[L(i, k)] = theta_in_wth[mwth(i) + k - 1];
      r_rho_levels[L(i, k)] = height_w3[mw3(i) + k - 1 - 1] + planet_radius;
      wetrho_rsq[L(i, k)] = wetrho_in_w3[mw3(i) + k - 1 - 1] * fipow(r_rho_levels[L(i, k)], 2);
    }
  }
  for (int i = 1; i <= seg_len; ++i) {
    totalppn[i - 1] = totalppn_2d[m2d(i) - 1];
    sin_theta_latitude[i - 1] = std::sin(latitude[m2d(i) - 1]);
  }

  gw_ussp(nlayers, 1, seg_len, 1, r_rho_levels.data(), r_theta_levels.data(), p_theta_levels.data(),
          sin_theta_latitude.data(), theta.data(), wetrho_rsq.data(), u_on_p.data(), v_on_p.data(), totalppn.data(),
          timestep, du_on_p.data(), dv_on_p.data(), dtemp_on_t.data(), ussp_heating, gwspec_eflux.data(),
          gwspec_sflux.data(), gwspec_wflux.data(), gwspec_nflux.data(), gwspec_ewacc, gwspec_nsacc, eon, false, son,
          won, false, non, false, false, false);

  for (int k = 1; k <= nlayers; ++k)
    for (int i = 1; i <= seg_len; ++i) {
      du_spectral_gwd[mw3(i) + k - 1 - 1] = du_on_p[L(i, k)];
      dv_spectral_gwd[mw3(i) + k - 1 - 1] = dv_on_p[L(i, k)];
      dtemp_spectral_gwd[mwth(i) + k - 1] = dtemp_on_t[L(i, k)];
    }
  for (int i = 1; i <= seg_len; ++i)
    dtemp_spectral_gwd[mwth(i) + 0 - 1] =
        dtemp_on_t[L(i, 1)] * exner_in_wth[mwth(i) + 0 - 1] / exner_in_wth[mwth(i) + 1 - 1];
  auto out = [&](double* tau, const std::vector<double>& f) {
    if (!tau) return;
    for (int k = 1; k <= nlayers; ++k)
      for (int i = 1; i <= seg_len; ++i) tau[mwth(i) + k - 1] = f[L(i, k)];
    for (int i = 1; i <= seg_len; ++i) tau[mwth(i) + 0 - 1] = f[L(i, 1)];
  };
  out(tau_east_spectral_gwd, gwspec_eflux);
  out(tau_south_spectral_gwd, gwspec_sflux);
  out(tau_west_spectral_gwd, gwspec_wflux);
  out(tau_north_spectral_gwd, gwspec_nflux);
}

#ifdef KOKKOS_ENABLE_CUDA
namespace gdev {

// One thread per column: the device copy of spectral_gwd_code with seg_len = 1 and the maps offset to the column.
struct SpectralGwdDevice {
  int32_t nlayers, ndf_w3, undf_w3, ndf_wth, undf_wth, ndf_2d, undf_2d, first;
  double *du, *dv, *dt;
  const double *u, *v, *wetrho, *exner, *theta, *hw3, *hwth, *totalppn, *latitude;
  double *te, *ts, *tw, *tn;
  const int32_t *map_w3, *map_wth, *map_2d;
  KOKKOS_INLINE_FUNCTION void operator()(const int c) const {
    const std::size_t col = std::size_t(first + c);
    spectral_gwd_code(nlayers, 1, du, dv, dt, u, v, wetrho, exner, theta, hw3, hwth, totalppn, latitude, te, ts, tw, tn, ndf_w3,
                      undf_w3, map_w3 + col * ndf_w3, ndf_wth, undf_wth, map_wth + col * ndf_wth, ndf_2d, undf_2d,
                      map_2d + col * ndf_2d);
  }
};

}  // namespace gdev
#endif  // KOKKOS_ENABLE_CUDA

namespace {

#ifdef KOKKOS_ENABLE_CUDA
// Runs the columns on the device; false when this call needs the host code. The host code of this kernel refuses nothing now;
// tools/gen_spectral_gwd_device.py stops when it gets a refusal without a condition in device_options_ok.
bool run_device(kcap::Record& r) {
  using devrun::DeviceTiming;
  if (!gdev_host::device_options_ok() || !gdev_host::tables_fit()) return false;
  const int columns = r.i4s("ncell_2d_no_halos");
  if (columns < 1) return true;
  // LFRIC_SPECTRAL_TIMING=1: the split of the time (support/device_run.hpp); LFRIC_SPECTRAL_STAGE=0: the managed fields in place
  static DeviceTiming timing("spectral_gwd", "LFRIC_SPECTRAL_TIMING");
  static const bool staged = !devrun::environment_is("LFRIC_SPECTRAL_STAGE", '0');
  timing.start(columns);
  gdev::SpectralGwdDevice f;
  f.nlayers = r.i4s("nlayers_du_spectral_gwd");
  f.ndf_w3 = r.i4s("ndf_w3");
  f.undf_w3 = r.i4s("undf_w3");
  f.ndf_wth = r.i4s("ndf_wtheta");
  f.undf_wth = r.i4s("undf_wtheta");
  f.ndf_2d = r.i4s("ndf_ads1_totalppn");
  f.undf_2d = r.i4s("undf_ads1_totalppn");
  devrun::DeviceArrays arrays(r, staged);
  arrays.inout("du_spectral_gwd_data", f.du);
  arrays.inout("dv_spectral_gwd_data", f.dv);
  arrays.inout("dtemp_spectral_gwd_data", f.dt);
  arrays.in("u_in_w3_data", f.u);
  arrays.in("v_in_w3_data", f.v);
  arrays.in("wetrho_in_w3_data", f.wetrho);
  arrays.in("exner_in_wth_data", f.exner);
  arrays.in("theta_data", f.theta);
  arrays.in("height_w3_data", f.hw3);
  arrays.in("height_wth_data", f.hwth);
  arrays.in("totalppn_data", f.totalppn);
  arrays.in("latitude_w3_data", f.latitude);
  arrays.in("map_w3", f.map_w3);
  arrays.in("map_wtheta", f.map_wth);
  arrays.in("map_ads1_totalppn", f.map_2d);
  // the stress diagnostics (one element unless wanted)
  f.te = f.ts = f.tw = f.tn = nullptr;
  if (r.get("tau_east_spectral_gwd_data").count() > 1) arrays.inout("tau_east_spectral_gwd_data", f.te);
  if (r.get("tau_south_spectral_gwd_data").count() > 1) arrays.inout("tau_south_spectral_gwd_data", f.ts);
  if (r.get("tau_west_spectral_gwd_data").count() > 1) arrays.inout("tau_west_spectral_gwd_data", f.tw);
  if (r.get("tau_north_spectral_gwd_data").count() > 1) arrays.inout("tau_north_spectral_gwd_data", f.tn);
  arrays.upload();
  timing.mark(DeviceTiming::upload, true);

  gdev::upload(Kokkos::DefaultExecutionSpace().cuda_stream(), ussp_heating);
  const std::size_t words = gdev::column_words(f.nlayers);
  const std::size_t fit = (std::size_t(256) << 20) / (words * 8) / devarena::column_lanes * devarena::column_lanes;
  const int chunk = int(std::max<std::size_t>(devarena::column_lanes, std::min<std::size_t>(8192, fit)));
  static devarena::DeviceBuffer arena_buffer;
  void* arena = arena_buffer.get(devarena::interleaved_bytes(std::min(chunk, columns), words));
  int last = 0;
  for (int first = 0; first < columns; first += chunk) {
    f.first = first;
    last = std::min(chunk, columns - first);
    devarena::column_launch_interleaved(f, last, arena, words);
  }
  timing.mark(DeviceTiming::launch, false);
  timing.mark(DeviceTiming::kernel, true);
  if (std::getenv("LFRIC_MDEV_PEAK"))
    std::fprintf(stderr, "spectral_gwd device: arena peak %zu of %zu words, %d columns\n",
                 devarena::interleaved_peak(arena, last, words), words, columns);
  arrays.copy_back();
  devphys::wait();
  timing.mark(DeviceTiming::copy_back, false);
  timing.stop();
  return true;
}
#endif  // KOKKOS_ENABLE_CUDA

void run(kcap::Record& r, const kcap::Context& ctx) {
  const lfric::NamelistFile& nml = ctx.config;
  const int nlayers = r.i4s("nlayers_du_spectral_gwd"), seg_len = r.i4s("ncell_2d_no_halos");
  level_heights_mod::init(nml);  // eta_theta_levels of the extrusion (um_L85 / um_L70 / specified)
  // planet_constants_mod, timestep_mod, g_wave_input_mod and the &spectral_gwd switch
  planet_constants_mod::init(nml);
  planet_constants_mod::init_radius(nml);
  timestep_mod::init(nml);
  g_wave_input_mod::init(nml);
  ussp_heating = nml.get_logical("spectral_gwd", "ussp_heating");
  // um_sizes_init(ncells): row_length = ncells, rows = 1; halos 0
  atm_fields_bounds_mod::set_bounds_all(seg_len, 1, nlayers);
  atm_fields_bounds_mod::set_bounds_uv_s();
#ifdef KOKKOS_ENABLE_CUDA
  // Opt-in (LFRIC_SPECTRAL_DEVICE=1): not built, tested or timed yet (JOURNAL 2026-12-22), so the host is the default.
  static const bool want_device = devrun::environment_is("LFRIC_SPECTRAL_DEVICE", '1');
  if (want_device && devphys::enabled() && run_device(r)) return;
  if (want_device && std::getenv("LFRIC_MDEV_PEAK"))
    std::fprintf(stderr, "spectral_gwd device: host fallback (enabled=%d)\n", int(devphys::enabled()));
#endif
  auto tau = [&](const char* name) -> double* {
    return r.get(name).count() == 1 ? nullptr : r.r8(name);
  };
  // The columns are independent and gw_ussp keeps no shared state (it takes its horizontal extent from its
  // arguments), so chunks of columns run in parallel (support/column_chunks.hpp).
  const int ndf_w3 = r.i4s("ndf_w3"), ndf_wth = r.i4s("ndf_wtheta"), ndf_2d = r.i4s("ndf_ads1_totalppn");
  for_column_chunks("spectral_gwd_chunks", seg_len, [&](const int first, const int n) {
    spectral_gwd_code(nlayers, n, r.r8("du_spectral_gwd_data"), r.r8("dv_spectral_gwd_data"),
                      r.r8("dtemp_spectral_gwd_data"), r.r8("u_in_w3_data"), r.r8("v_in_w3_data"),
                      r.r8("wetrho_in_w3_data"), r.r8("exner_in_wth_data"), r.r8("theta_data"),
                      r.r8("height_w3_data"), r.r8("height_wth_data"), r.r8("totalppn_data"),
                      r.r8("latitude_w3_data"), tau("tau_east_spectral_gwd_data"), tau("tau_south_spectral_gwd_data"),
                      tau("tau_west_spectral_gwd_data"), tau("tau_north_spectral_gwd_data"), ndf_w3,
                      r.i4s("undf_w3"), r.i4("map_w3") + first * ndf_w3, ndf_wth, r.i4s("undf_wtheta"),
                      r.i4("map_wtheta") + first * ndf_wth, ndf_2d, r.i4s("undf_ads1_totalppn"),
                      r.i4("map_ads1_totalppn") + first * ndf_2d);
  });
}

}  // namespace

LFRIC_KCAP_KERNEL("spectral_gwd", run);

}  // namespace lfric::physics
