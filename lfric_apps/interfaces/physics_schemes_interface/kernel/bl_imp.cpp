// bl_imp_kernel_mod (lfric_atm), ported bit for bit.
#include "interfaces/physics_schemes_interface/kernel/bl_imp.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

#include "support/fortran.hpp"
#include "support/column_chunks.hpp"
#include "support/device_physics.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/bdy_impl3.hpp"
#include "support/farray.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/extrusion_config_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#ifdef KOKKOS_ENABLE_CUDA
#include "science/physics_schemes/um/bl_device_gen.hpp"
#endif

namespace lfric::physics {

void bl_imp_code(int32_t nlayers, int32_t seg_len, int32_t loop, const double* theta_in_wth,
                 const double* exner_in_wth, const double* m_v_n, const double* m_cl_n, const double* m_cf_n,
                 const double* theta_latest, const double* height_w3, const double* height_wth, const double* m_v,
                 const double* m_cl, const double* m_cf, const double* dtrdz_tq_bl, const double* rdz_tq_bl,
                 const int32_t* blend_height_tq, const int32_t* bl_type_ind, const double* rhokh_bl,
                 double* moist_flux_bl, double* heat_flux_bl, double* dqw_wth, double* dtl_wth, double* dqw_nt_wth,
                 double* dtl_nt_wth, double* qw_wth, double* tl_wth, double* ct_ctq_wth, double* dqw1_2d,
                 double* dtl1_2d, double* ct_ctq1_2d, int32_t ndf_wth, int32_t, const int32_t* map_wth,
                 int32_t ndf_w3, int32_t, const int32_t* map_w3, int32_t ndf_2d, int32_t, const int32_t* map_2d,
                 int32_t ndf_bl, int32_t, const int32_t* map_bl) {
  using namespace bl_option_mod;
  const int bl_levels = nlsizes_namelist_mod::bl_levels;
  const double planet_radius = extrusion_config_mod::planet_radius;
  const double sqrt2 = std::sqrt(2.0);

  // Fortran f(i) is f[i - 1]; map(1,i) is map[(i-1)*ndf].
  auto wth = [&](int i) { return map_wth[(i - 1) * ndf_wth]; };
  auto w3 = [&](int i) { return map_w3[(i - 1) * ndf_w3]; };
  auto d2 = [&](int i) { return map_2d[(i - 1) * ndf_2d]; };
  auto bl = [&](int i) { return map_bl[(i - 1) * ndf_bl]; };

  // Local arrays, uninitialised (signalling NaN) until set.
  A2<double> t_latest(1, seg_len, 1, nlayers), q_latest(1, seg_len, 1, nlayers), qcl_latest(1, seg_len, 1, nlayers),
      qcf_latest(1, seg_len, 1, nlayers), t(1, seg_len, 1, nlayers), r_rho_levels(1, seg_len, 1, nlayers);
  A2<double> fqw(1, seg_len, 1, bl_levels), ftl(1, seg_len, 1, bl_levels), rhokh(1, seg_len, 1, bl_levels),
      dtrdz_charney_grid(1, seg_len, 1, bl_levels), rdz_charney_grid(1, seg_len, 1, bl_levels),
      qw(1, seg_len, 1, bl_levels), tl(1, seg_len, 1, bl_levels), dqw(1, seg_len, 1, bl_levels),
      dtl(1, seg_len, 1, bl_levels), ct_ctq(1, seg_len, 1, bl_levels), dqw_nt(1, seg_len, 1, bl_levels),
      dtl_nt(1, seg_len, 1, bl_levels);
  A2<double> q(1, seg_len, 0, nlayers), qcl(1, seg_len, 0, nlayers), qcf(1, seg_len, 0, nlayers),
      r_theta_levels(1, seg_len, 0, nlayers);
  A1<double> gamma1(1, seg_len), gamma2(1, seg_len), ctctq1_1(1, seg_len), dqw1_1(1, seg_len), dtl1_1(1, seg_len);
  A1<int> k_blend_tq(1, seg_len);
  A1<double> i1(1, seg_len), e1(1, seg_len), e2(1, seg_len);
  bool l_correct;

  for (int i = 1; i <= seg_len; ++i) {
    for (int k = 1; k <= nlayers; ++k) {
      t(i, k) = theta_in_wth[wth(i) + k - 1] * exner_in_wth[wth(i) + k - 1];
      r_rho_levels(i, k) = height_w3[w3(i) + k - 1 - 1] + planet_radius;
      q(i, k) = m_v_n[wth(i) + k - 1];
      qcl(i, k) = m_cl_n[wth(i) + k - 1];
    }
  }
  if (l_noice_in_turb) {
    for (int k = 1; k <= nlayers; ++k)
      for (int i = 1; i <= seg_len; ++i) qcf(i, k) = 0.0;
  } else {
    for (int i = 1; i <= seg_len; ++i)
      for (int k = 1; k <= nlayers; ++k) qcf(i, k) = m_cf_n[wth(i) + k - 1];
  }

  for (int i = 1; i <= seg_len; ++i) r_theta_levels(i, 0) = height_wth[wth(i) + 0 - 1] + planet_radius;

  for (int i = 1; i <= seg_len; ++i) {
    for (int k = 1; k <= bl_levels; ++k) {
      rhokh(i, k) = rhokh_bl[w3(i) + k - 1 - 1];
      fqw(i, k) = moist_flux_bl[w3(i) + k - 1 - 1];
      ftl(i, k) = heat_flux_bl[w3(i) + k - 1 - 1];
      dtrdz_charney_grid(i, k) = dtrdz_tq_bl[wth(i) + k - 1];
      rdz_charney_grid(i, k) = rdz_tq_bl[w3(i) + k - 1 - 1];
    }
    k_blend_tq(i) = blend_height_tq[d2(i) - 1];
  }
  if (loop == 2) {
    for (int i = 1; i <= seg_len; ++i)
      for (int k = 1; k <= bl_levels; ++k) {
        dqw(i, k) = dqw_wth[wth(i) + k - 1];
        dtl(i, k) = dtl_wth[wth(i) + k - 1];
      }
  } else {
    for (int i = 1; i <= seg_len; ++i) {
      dqw(i, 1) = 0.0;
      dtl(i, 1) = 0.0;
      ct_ctq(i, 1) = 0.0;
    }
  }

  for (int i = 1; i <= seg_len; ++i) {
    for (int k = 1; k <= nlayers; ++k) {
      t_latest(i, k) = theta_latest[wth(i) + k - 1] * exner_in_wth[wth(i) + k - 1];
      q_latest(i, k) = m_v[wth(i) + k - 1];
      qcl_latest(i, k) = m_cl[wth(i) + k - 1];
    }
  }
  if (l_noice_in_turb) {
    for (int k = 1; k <= nlayers; ++k)
      for (int i = 1; i <= seg_len; ++i) qcf_latest(i, k) = 0.0;
  } else {
    for (int i = 1; i <= seg_len; ++i)
      for (int k = 1; k <= nlayers; ++k) qcf_latest(i, k) = m_cf[wth(i) + k - 1];
  }

  for (int i = 1; i <= seg_len; ++i) {
    const double p1 = bl_type_ind[bl(i) + 0 - 1] * pstb + (1.0 - bl_type_ind[bl(i) + 0 - 1]) * puns;
    const double p2 = bl_type_ind[bl(i) + 1 - 1] * pstb + (1.0 - bl_type_ind[bl(i) + 1 - 1]) * puns;
    const double pnonl = fmax2(p1, p2);
    i1(i) = (1.0 + 1.0 / sqrt2) * (1.0 + pnonl);
    e1(i) = (1.0 + 1.0 / sqrt2) * (pnonl + (1.0 / sqrt2) + std::sqrt(pnonl * (sqrt2 - 1.0) + 0.5));
    e2(i) = (1.0 + 1.0 / sqrt2) * (pnonl + (1.0 / sqrt2) - std::sqrt(pnonl * (sqrt2 - 1.0) + 0.5));
    gamma1(i) = i1(i);
  }

  if (loop == 1) {
    for (int i = 1; i <= seg_len; ++i) gamma2(i) = i1(i) - e1(i);
    l_correct = false;
  } else {
    for (int i = 1; i <= seg_len; ++i) gamma2(i) = i1(i) - e2(i);
    l_correct = true;
  }

  A1<double> gamma_in(1, bl_levels);
  for (int k = 1; k <= bl_levels; ++k) gamma_in(k) = alpha_cd(k);

  bdy_impl3(seg_len, bl_levels, l_correct, q, qcl, qcf, q_latest, qcl_latest, qcf_latest, t, t_latest,
            dtrdz_charney_grid, rhokh, rdz_charney_grid, gamma1, gamma2, gamma_in, r_theta_levels, r_rho_levels,
            k_blend_tq, fqw, ftl, dqw, dtl, dqw_nt, dtl_nt, qw, tl, ct_ctq, dqw1_1, dtl1_1, ctctq1_1);

  for (int k = 1; k <= bl_levels; ++k) {
    for (int i = 1; i <= seg_len; ++i) {
      dqw_wth[wth(i) + k - 1] = dqw(i, k);
      dtl_wth[wth(i) + k - 1] = dtl(i, k);
      dqw_nt_wth[wth(i) + k - 1] = dqw_nt(i, k);
      dtl_nt_wth[wth(i) + k - 1] = dtl_nt(i, k);
      ct_ctq_wth[wth(i) + k - 1] = ct_ctq(i, k);
    }
  }
  if (loop == 1) {
    for (int k = 1; k <= bl_levels; ++k)
      for (int i = 1; i <= seg_len; ++i) {
        qw_wth[wth(i) + k - 1] = qw(i, k);
        tl_wth[wth(i) + k - 1] = tl(i, k);
      }
    for (int i = 1; i <= seg_len; ++i) {
      dqw1_2d[d2(i) - 1] = dqw1_1(i);
      dtl1_2d[d2(i) - 1] = dtl1_1(i);
      ct_ctq1_2d[d2(i) - 1] = ctctq1_1(i);
    }
  } else {
    for (int k = 0; k <= bl_levels - 1; ++k)
      for (int i = 1; i <= seg_len; ++i) {
        heat_flux_bl[w3(i) + k - 1] = ftl(i, k + 1);
        moist_flux_bl[w3(i) + k - 1] = fqw(i, k + 1);
      }
    if (flux_bc_opt == specified_fluxes_only)
      for (int i = 1; i <= seg_len; ++i) dtl1_2d[d2(i) - 1] = dtl(i, 1);
  }
}

#ifdef KOKKOS_ENABLE_CUDA
namespace bl_imp_dev {

// One thread per column: the device copy of bl_imp_code (science/physics_schemes/um/bl_device_gen.hpp, generated from the
// host code) with seg_len = 1 and the maps offset to the column, the same call the host makes for a chunk of one column.
struct BlImpDevice {
  int32_t first;
  int32_t nlayers;
  int32_t loop;
  const double* theta_in_wth;
  const double* exner_in_wth;
  const double* m_v_n;
  const double* m_cl_n;
  const double* m_cf_n;
  const double* theta_latest;
  const double* height_w3;
  const double* height_wth;
  const double* m_v;
  const double* m_cl;
  const double* m_cf;
  const double* dtrdz_tq_bl;
  const double* rdz_tq_bl;
  const int32_t* blend_height_tq;
  const int32_t* bl_type_ind;
  const double* rhokh_bl;
  double* moist_flux_bl;
  double* heat_flux_bl;
  double* dqw_wth;
  double* dtl_wth;
  double* dqw_nt_wth;
  double* dtl_nt_wth;
  double* qw_wth;
  double* tl_wth;
  double* ct_ctq_wth;
  double* dqw1_2d;
  double* dtl1_2d;
  double* ct_ctq1_2d;
  int32_t ndf_wth;
  int32_t unused32;
  const int32_t* map_wth;
  int32_t ndf_w3;
  int32_t unused35;
  const int32_t* map_w3;
  int32_t ndf_2d;
  int32_t unused38;
  const int32_t* map_2d;
  int32_t ndf_bl;
  int32_t unused41;
  const int32_t* map_bl;
  KOKKOS_INLINE_FUNCTION void operator()(const int c) const {
    const int32_t col = first + c;
    bdev::bl_imp_code(nlayers,
                      1,
                      loop,
                      theta_in_wth,
                      exner_in_wth,
                      m_v_n,
                      m_cl_n,
                      m_cf_n,
                      theta_latest,
                      height_w3,
                      height_wth,
                      m_v,
                      m_cl,
                      m_cf,
                      dtrdz_tq_bl,
                      rdz_tq_bl,
                      blend_height_tq,
                      bl_type_ind,
                      rhokh_bl,
                      moist_flux_bl,
                      heat_flux_bl,
                      dqw_wth,
                      dtl_wth,
                      dqw_nt_wth,
                      dtl_nt_wth,
                      qw_wth,
                      tl_wth,
                      ct_ctq_wth,
                      dqw1_2d,
                      dtl1_2d,
                      ct_ctq1_2d,
                      ndf_wth,
                      unused32,
                      map_wth + std::size_t(col) * ndf_wth,
                      ndf_w3,
                      unused35,
                      map_w3 + std::size_t(col) * ndf_w3,
                      ndf_2d,
                      unused38,
                      map_2d + std::size_t(col) * ndf_2d,
                      ndf_bl,
                      unused41,
                      map_bl + std::size_t(col) * ndf_bl);
  }
};

}  // namespace bl_imp_dev

namespace {

// Bytes of arena per column thread.
std::size_t bl_imp_arena_bytes(const int nlayers) { return std::size_t(4000) * nlayers + 65536; }

// Runs the columns on the device; false when this call needs the host code.
bool run_device_bl_imp(kcap::Record& r, const int seg_len) {
  using bl_imp_dev::BlImpDevice;
  if (seg_len < 1) return true;
  BlImpDevice f;
  int slot = 0;
  const auto in = [&](const char* name) { return devphys::mirror(r, name, slot++); };
  const auto m_theta_in_wth = in("theta_data");
  const auto m_exner_in_wth = in("exner_in_wth_data");
  const auto m_m_v_n = in("mr_n_data");
  const auto m_m_cl_n = in("mr_n_1_data");
  const auto m_m_cf_n = in("mrn_ice_data");
  const auto m_theta_latest = in("theta_latest_data");
  const auto m_height_w3 = in("height_w3_data");
  const auto m_height_wth = in("height_wth_data");
  const auto m_m_v = in("mr_data");
  const auto m_m_cl = in("mr_1_data");
  const auto m_m_cf = in("mr_ice_data");
  const auto m_dtrdz_tq_bl = in("dtrdz_tq_bl_data");
  const auto m_rdz_tq_bl = in("rdz_w3_data");
  const auto m_blend_height_tq = in("blend_height_tq_data");
  const auto m_bl_type_ind = in("bl_type_ind_data");
  const auto m_rhokh_bl = in("rhokh_data");
  const auto m_moist_flux_bl = in("fqw_data");
  const auto m_heat_flux_bl = in("ftl_data");
  const auto m_dqw_wth = in("dqw_data");
  const auto m_dtl_wth = in("dtl_data");
  const auto m_dqw_nt_wth = in("dqw_nt_data");
  const auto m_dtl_nt_wth = in("dtl_nt_data");
  const auto m_qw_wth = in("qw_data");
  const auto m_tl_wth = in("tl_data");
  const auto m_ct_ctq_wth = in("ct_ctq_data");
  const auto m_dqw1_2d = in("dqw1_data");
  const auto m_dtl1_2d = in("dtl1_data");
  const auto m_ct_ctq1_2d = in("ct_ctq1_data");
  const auto m_map_wth = in("map_wtheta");
  const auto m_map_w3 = in("map_w3");
  const auto m_map_2d = in("map_ads1_blend_height_tq");
  const auto m_map_bl = in("map_ads2_bl_type_ind");
  f.nlayers = r.i4s("nlayers_theta");
  f.loop = r.i4s("loop");
  f.theta_in_wth = m_theta_in_wth.ptr<double>();
  f.exner_in_wth = m_exner_in_wth.ptr<double>();
  f.m_v_n = m_m_v_n.ptr<double>();
  f.m_cl_n = m_m_cl_n.ptr<double>();
  f.m_cf_n = m_m_cf_n.ptr<double>();
  f.theta_latest = m_theta_latest.ptr<double>();
  f.height_w3 = m_height_w3.ptr<double>();
  f.height_wth = m_height_wth.ptr<double>();
  f.m_v = m_m_v.ptr<double>();
  f.m_cl = m_m_cl.ptr<double>();
  f.m_cf = m_m_cf.ptr<double>();
  f.dtrdz_tq_bl = m_dtrdz_tq_bl.ptr<double>();
  f.rdz_tq_bl = m_rdz_tq_bl.ptr<double>();
  f.blend_height_tq = m_blend_height_tq.ptr<int32_t>();
  f.bl_type_ind = m_bl_type_ind.ptr<int32_t>();
  f.rhokh_bl = m_rhokh_bl.ptr<double>();
  f.moist_flux_bl = m_moist_flux_bl.ptr<double>();
  f.heat_flux_bl = m_heat_flux_bl.ptr<double>();
  f.dqw_wth = m_dqw_wth.ptr<double>();
  f.dtl_wth = m_dtl_wth.ptr<double>();
  f.dqw_nt_wth = m_dqw_nt_wth.ptr<double>();
  f.dtl_nt_wth = m_dtl_nt_wth.ptr<double>();
  f.qw_wth = m_qw_wth.ptr<double>();
  f.tl_wth = m_tl_wth.ptr<double>();
  f.ct_ctq_wth = m_ct_ctq_wth.ptr<double>();
  f.dqw1_2d = m_dqw1_2d.ptr<double>();
  f.dtl1_2d = m_dtl1_2d.ptr<double>();
  f.ct_ctq1_2d = m_ct_ctq1_2d.ptr<double>();
  f.ndf_wth = r.i4s("ndf_wtheta");
  f.unused32 = r.i4s("undf_wtheta");
  f.map_wth = m_map_wth.ptr<int32_t>();
  f.ndf_w3 = r.i4s("ndf_w3");
  f.unused35 = r.i4s("undf_w3");
  f.map_w3 = m_map_w3.ptr<int32_t>();
  f.ndf_2d = r.i4s("ndf_ads1_blend_height_tq");
  f.unused38 = r.i4s("undf_ads1_blend_height_tq");
  f.map_2d = m_map_2d.ptr<int32_t>();
  f.ndf_bl = r.i4s("ndf_ads2_bl_type_ind");
  f.unused41 = r.i4s("undf_ads2_bl_type_ind");
  f.map_bl = m_map_bl.ptr<int32_t>();
  const auto t_launch = std::chrono::steady_clock::now();
  cudaStream_t stream = Kokkos::DefaultExecutionSpace().cuda_stream();
  bdev::upload(stream);
  // The columns run in chunks so that the per-thread arenas stay a modest managed buffer.
  const std::size_t slice = bl_imp_arena_bytes(f.nlayers);
  const int chunk = int(std::max<std::size_t>(64, std::min<std::size_t>(4096, (std::size_t(192) << 20) / slice)));
  void* arena = devphys::scratch(slot, std::size_t(std::min(chunk, seg_len)) * slice);
  for (int first = 0; first < seg_len; first += chunk) {
    f.first = first;
    devarena::column_launch(f, std::min(chunk, seg_len - first), arena, slice);
  }
  devphys::wait();
  if (std::getenv("LFRIC_BDEV_PEAK")) {  // the highest arena use of any column (to size bl_imp_arena_bytes)
    std::size_t peak = 0;
    for (int c = 0; c < std::min(chunk, seg_len); ++c)
      peak = std::max(peak, reinterpret_cast<const std::size_t*>(static_cast<const char*>(arena) + std::size_t(c) * slice)[2]);
    std::fprintf(stderr, "bl_imp device: arena peak %zu of %zu bytes, %d columns, launch+kernel %.3f s\n", peak, slice, seg_len,
                 std::chrono::duration<double>(std::chrono::steady_clock::now() - t_launch).count());
  }
  for (const auto* m : {
    &m_moist_flux_bl, &m_heat_flux_bl, &m_dqw_wth, &m_dtl_wth, &m_dqw_nt_wth, &m_dtl_nt_wth,
    &m_qw_wth, &m_tl_wth, &m_ct_ctq_wth, &m_dqw1_2d, &m_dtl1_2d, &m_ct_ctq1_2d})
    m->out();
  for (const auto* m : {
    &m_theta_in_wth, &m_exner_in_wth, &m_m_v_n, &m_m_cl_n, &m_m_cf_n, &m_theta_latest,
    &m_height_w3, &m_height_wth, &m_m_v, &m_m_cl, &m_m_cf, &m_dtrdz_tq_bl,
    &m_rdz_tq_bl, &m_blend_height_tq, &m_bl_type_ind, &m_rhokh_bl, &m_map_wth, &m_map_w3,
    &m_map_2d, &m_map_bl})
    m->done();
  return true;
}

}  // namespace
#endif  // KOKKOS_ENABLE_CUDA

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  nlsizes_namelist_mod::init_bl_levels(ctx.config);
  bl_option_mod::init(ctx.config);
  planet_constants_mod::init(ctx.config);
  extrusion_config_mod::init_planet_radius(ctx.config);
#ifdef KOKKOS_ENABLE_CUDA
  if (devphys::enabled() && run_device_bl_imp(r, r.i4s("ncell_2d_no_halos"))) return;
#endif
  // The columns are independent and the call tree writes no shared state, so the chunks of columns run in
  // parallel (support/column_chunks.hpp).
  for_column_chunks("bl_imp_chunks", r.i4s("ncell_2d_no_halos"), [&](const int first, const int n) {
    bl_imp_code(r.i4s("nlayers_theta"), n, r.i4s("loop"), r.r8("theta_data"),
                r.r8("exner_in_wth_data"), r.r8("mr_n_data"), r.r8("mr_n_1_data"), r.r8("mrn_ice_data"),
                r.r8("theta_latest_data"), r.r8("height_w3_data"), r.r8("height_wth_data"), r.r8("mr_data"),
                r.r8("mr_1_data"), r.r8("mr_ice_data"), r.r8("dtrdz_tq_bl_data"), r.r8("rdz_w3_data"),
                r.i4("blend_height_tq_data"), r.i4("bl_type_ind_data"), r.r8("rhokh_data"), r.r8("fqw_data"),
                r.r8("ftl_data"), r.r8("dqw_data"), r.r8("dtl_data"), r.r8("dqw_nt_data"), r.r8("dtl_nt_data"),
                r.r8("qw_data"), r.r8("tl_data"), r.r8("ct_ctq_data"), r.r8("dqw1_data"), r.r8("dtl1_data"),
                r.r8("ct_ctq1_data"), r.i4s("ndf_wtheta"), r.i4s("undf_wtheta"), r.i4("map_wtheta") + first * r.i4s("ndf_wtheta"),
                r.i4s("ndf_w3"), r.i4s("undf_w3"), r.i4("map_w3") + first * r.i4s("ndf_w3"), r.i4s("ndf_ads1_blend_height_tq"),
                r.i4s("undf_ads1_blend_height_tq"), r.i4("map_ads1_blend_height_tq") + first * r.i4s("ndf_ads1_blend_height_tq"),
                r.i4s("ndf_ads2_bl_type_ind"), r.i4s("undf_ads2_bl_type_ind"), r.i4("map_ads2_bl_type_ind") + first * r.i4s("ndf_ads2_bl_type_ind"));
  });
}

}  // namespace

LFRIC_KCAP_KERNEL("bl_imp", run);
LFRIC_KCAP_DEVICE_KERNEL("bl_imp");

}  // namespace lfric::physics
