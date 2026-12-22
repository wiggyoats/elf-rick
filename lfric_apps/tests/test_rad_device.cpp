// The device kernels of the radiation (socrates/rad_device_kernels.hpp) and the path around them (socrates/rad_device.hpp) against
// the host routines they replace, on made-up inputs, bit for bit. No reference data; the expected values are the host's, which the
// kcap and regression tests check against the Fortran.
//
// Each kernel runs on the host's threads and, in a CUDA build, on the device too. From the smallest piece up, so that the first test
// that fails says where to look:
//   layer coefficients      ClearLayer                  single_scattering, rescale_tau_omega, two_coeff or two_coeff_fast_lw, ir_source
//   solver                  ClearSolve                  column_solver
//   mix solver              MixSolve::hogan, app_scat   solver_mix_direct_hogan, mix_app_scat
//   mix column              MixLayer, MixSolve          mix_column
//   gas tables              GasLayer                    radiance_calc's k_abs_layer, inside and at the edges of the tables
//   sums                    SumFields                   augment_channel, augment_tiled_radiance
//   radiance                rad_dev::run_tasks          radiance_calc, for segments of several columns in one batch
#include <catch2/catch_test_macros.hpp>

#include <Kokkos_Core.hpp>

#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "socrates/augment_channel_mod.hpp"
#include "socrates/augment_tiled_radiance.hpp"
#include "socrates/column_solver.hpp"
#include "socrates/ir_source.hpp"
#include "socrates/mix_app_scat.hpp"
#include "socrates/mix_column.hpp"
#include "socrates/modules/def_mcica.hpp"
#include "socrates/modules/rad_pcf.hpp"
#include "socrates/rad_device.hpp"
#include "socrates/rad_device_kernels.hpp"
#include "socrates/radiance_calc.hpp"
#include "socrates/rescale_tau_omega.hpp"
#include "socrates/single_scattering.hpp"
#include "socrates/socrates_set_dimen.hpp"
#include "socrates/solver_mix_direct_hogan.hpp"
#include "socrates/two_coeff.hpp"
#include "socrates/two_coeff_fast_lw.hpp"

using namespace lfric::physics;
namespace rd = lfric::physics::rad_dev;
namespace pcf = lfric::physics::rad_pcf;

// (a named namespace: CUDA does not take kernels of types without external linkage)
namespace rad_device_test {

using Host = Kokkos::DefaultHostExecutionSpace;
using Device = Kokkos::DefaultExecutionSpace;
constexpr bool has_device = !std::is_same_v<Host, Device>;

// Memory that the host and the kernels both reach.
#ifdef KOKKOS_ENABLE_CUDA
using Space = Kokkos::SharedSpace;
#else
using Space = Kokkos::HostSpace;
#endif

class Memory {
  std::vector<void*> blocks_;

 public:
  Memory() = default;
  Memory(const Memory&) = delete;
  Memory& operator=(const Memory&) = delete;
  ~Memory() {
    Kokkos::fence();
    for (void* p : blocks_) Kokkos::kokkos_free<Space>(p);
  }
  template <class T>
  T* get(const long n, const T fill) {
    T* p = static_cast<T*>(Kokkos::kokkos_malloc<Space>("rad_device_test", std::size_t(std::max(n, 1L)) * sizeof(T)));
    blocks_.push_back(p);
    for (long i = 0; i < n; ++i) p[i] = fill;
    return p;
  }
  // (work arrays start as NaN: a kernel that reads what nobody set gives a NaN)
  rd::D arr(const long nc, const long n2, const long n3 = 1) {
    return {get<double>(nc * n2 * n3, std::numeric_limits<double>::quiet_NaN()), nc, n2};
  }
  const int* ints(const std::vector<int>& v) {
    int* p = get<int>(long(v.size()), 0);
    std::copy(v.begin(), v.end(), p);
    return p;
  }
  const double* reals(const std::vector<double>& v) {
    double* p = get<double>(long(v.size()), 0.0);
    std::copy(v.begin(), v.end(), p);
    return p;
  }
};

template <class Exec, class Kernel>
void run(const Kernel& k, const long n) {
  Kokkos::parallel_for("rad_device_test", Kokkos::RangePolicy<Exec, Kokkos::IndexType<long>>(Exec(), 0, n), k);
  Kokkos::fence();
}

// Calls test(run) with something that runs a kernel over n indices, on the host's threads and then on the device.
template <class Test>
void on_each_space(const Test& test) {
  {
    INFO("kernels on the host's threads");
    test([](const auto& k, const long n) { run<Host>(k, n); });
  }
  if constexpr (has_device) {
    INFO("kernels on the device");
    test([](const auto& k, const long n) { run<Device>(k, n); });
  }
}

// ---- inputs: the same numbers on every machine
class Random {
  std::uint64_t s_;

 public:
  explicit Random(const std::uint64_t seed) : s_(seed * 0x9E3779B97F4A7C15ULL + 1) {}
  std::uint64_t bits() {  // splitmix64
    std::uint64_t z = (s_ += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
  }
  double uniform(const double lo = 0.0, const double hi = 1.0) { return lo + (hi - lo) * (double(bits() >> 11) * 0x1p-53); }
  double log_uniform(const double lo, const double hi) { return std::exp(uniform(std::log(lo), std::log(hi))); }
  int integer(const int lo, const int hi) { return lo + int(bits() % std::uint64_t(hi - lo + 1)); }
};

std::uint64_t bits(const double x) {
  std::uint64_t b;
  std::memcpy(&b, &x, sizeof b);
  return b;
}

// Counts the values that differ and remembers the first.
struct Compare {
  long n = 0, bad = 0;
  std::string first;
  void operator()(const double host, const double kernel, const char* what, const int a = 0, const int b = 0, const int c = 0) {
    ++n;
    if (bits(host) == bits(kernel) || (std::isnan(host) && std::isnan(kernel))) return;
    if (bad++ == 0) {
      char s[200];
      std::snprintf(s, sizeof s, "%s(%d, %d, %d): host %a, kernel %a", what, a, b, c, host, kernel);
      first = s;
    }
  }
  void check() const {
    INFO(bad << " of " << n << " values differ; the first: " << first);
    CHECK(n > 0);
    CHECK(bad == 0);
  }
};

template <class T, int N>
void fill(Fal<T, N>& a, const T v) {
  for (T& x : a.store) x = v;
}
template <class F>
void fill_with(Fal<double, 2>& a, const F& f) {
  for (int k = a.lbound(2); k <= a.ubound(2); ++k)
    for (int l = a.lbound(1); l <= a.ubound(1); ++l) a(l, k) = f(l, k);
}
Fal<double, 1> real1(const int lo, const int hi) {
  Fal<double, 1> a;
  a.allocate(lo, hi);
  return a;
}
Fal<double, 2> real2(const int n, const int lo, const int hi) {
  Fal<double, 2> a;
  a.allocate(1, n, lo, hi);
  return a;
}
Fal<double, 3> real3(const int n, const int lo, const int hi, const int lo3, const int hi3) {
  Fal<double, 3> a;
  a.allocate(1, n, lo, hi, lo3, hi3);
  return a;
}

// a Band with the options and sizes that every kernel reads
rd::Band band(const int nc, const int nl, const bool solar) {
  rd::Band b;
  b.nc = nc;
  b.nl = nl;
  b.solar = solar;
  b.rescale = true;
  b.quad = !solar;
  b.pifm80 = solar;
  b.temp_max = std::log(1.0 / std::numeric_limits<double>::epsilon());
  return b;
}

int two_stream_of(const bool solar) { return solar ? pcf::ip_pifm80 : pcf::ip_elsasser; }

strctrl control_of(const bool solar) {
  strctrl c;
  c.isolir = solar ? pcf::ip_solar : pcf::ip_infra_red;
  c.i_2stream = two_stream_of(solar);
  c.i_angular_integration = pcf::ip_two_stream;
  c.l_ir_source_quad = !solar;
  return c;
}

// ---------------------------------------------------------------------------------------------------------------------
// Layer coefficients

struct LayerCase {
  bool solar;
  int method;
  bool rescale, quad, mix;  // mix: a cloudy column of mix_column, which takes two_coeff for the k-terms without scattering too
};

void test_layer(const LayerCase& t) {
  INFO("solar " << t.solar << ", i_scatter_method " << t.method << ", rescale " << t.rescale << ", quad " << t.quad << ", mix " << t.mix);
  const int nc = 400, nl = 7;
  Random r(11);
  auto mass = real2(nc, 1, nl), kg = mass, ks = mass, kgas = mass, fwd = mass, asym = mass, dp = mass, dp2 = mass;
  auto sec = real1(1, nc);
  for (int l = 1; l <= nc; ++l) {
    sec(l) = r.log_uniform(1.0, 50.0);
    for (int i = 1; i <= nl; ++i) {
      // optical depths from nothing to opaque, on both sides of the switch in the quadratic source
      const double tau = l % 11 == 0 ? 0.0 : l % 7 == 0 ? r.uniform(0.5, 1.5) * 0x1p-13 : r.log_uniform(1e-14, 1e5);
      const double omega = l % 13 == 0 ? 0.0 : l % 5 == 0 ? 1.0 - r.log_uniform(1e-17, 1e-3) : r.uniform();
      mass(l, i) = r.log_uniform(1.0, 1e4);
      const double k = tau / mass(l, i), split = l % 17 == 0 ? 1.0 : r.uniform(omega, 1.0);
      kg(l, i) = k * split;
      kgas(l, i) = k - kg(l, i);
      ks(l, i) = std::min(omega * k, kg(l, i));
      asym(l, i) = r.uniform(-0.2, 0.95);
      fwd(l, i) = asym(l, i) * asym(l, i);
      dp(l, i) = r.uniform(-10.0, 10.0);
      dp2(l, i) = r.uniform(-1.0, 1.0);
    }
  }
  // host
  auto tau = mass, omega = mass, trans = mass, reflect = mass, trans_0 = mass, dir = mass, path = mass, s_up = mass, s_down = mass;
  auto sc = real3(nc, 1, nl, 1, 2);
  fill(reflect, 0.0);
  int ierr = 0;
  strctrl control = control_of(t.solar);
  control.l_ir_source_quad = t.quad;
  single_scattering(t.method, nc, 1, nl, mass.p, kg.p, ks.p, kgas.p, tau.p, omega.p, nc, nl, 1, nl);
  if (t.rescale) rescale_tau_omega(nc, 1, nl, tau.p, omega.p, fwd.p, nc, nl, 1);
  if (rd::scatters(t.method) || t.mix)
    two_coeff(ierr, control, nc, 1, nl, control.i_2stream, asym.p, omega.p, dir.p, tau.p, control.isolir, sec.p, path.p, trans.p, reflect.p, dir.p,
              trans_0.p, sc.p, nc, 1, nl, 1, nl, 2);
  else
    two_coeff_fast_lw(nc, 1, nl, t.quad, tau.p, trans.p, sc.p, nc, nl, 1, nl, 2);
  if (!t.solar) ir_source(nc, 1, nl, sc.p, dp.p, t.quad, dp2.p, s_down.p, s_up.p, nc, nl, 2);

  on_each_space([&](const auto& launch) {
    Memory m;
    rd::Band b = band(nc, nl, t.solar);
    b.n_term = 1;
    b.rescale = t.rescale;
    b.quad = t.quad;
    b.mode = t.mix ? rd::cloud_mix_hogan : rd::cloud_mcica;
    b.term_scatter = m.ints({t.method});
    b.cloudy = m.ints(std::vector<int>(nc, t.mix));
    b.cloud_top = m.ints(std::vector<int>(nc, 0));
    b.sec_0 = m.arr(nc, 1);
    for (rd::D* a : {&b.mass, &b.k_grey_tot, &b.k_ext_scat, &b.k_major, &b.forward, &b.asym, &b.diff_planck, &b.diff_planck_2, &b.trans, &b.reflect, &b.s1,
                     &b.s2, &b.trans_0})
      *a = m.arr(nc, nl);
    for (int c = 0; c < nc; ++c) {
      b.sec_0(c) = sec(c + 1);
      for (int i = 0; i < nl; ++i) {
        b.mass(c, i) = mass(c + 1, i + 1);
        b.k_grey_tot(c, i) = kg(c + 1, i + 1);
        b.k_ext_scat(c, i) = ks(c + 1, i + 1);
        b.k_major(c, i) = kgas(c + 1, i + 1);
        b.forward(c, i) = fwd(c + 1, i + 1);
        b.asym(c, i) = asym(c + 1, i + 1);
        b.diff_planck(c, i) = dp(c + 1, i + 1);
        b.diff_planck_2(c, i) = dp2(c + 1, i + 1);
      }
    }
    launch(rd::ClearLayer{b}, long(nc) * nl);
    Compare same;
    for (int i = 0; i < nl; ++i)
      for (int c = 0; c < nc; ++c) {
        same(trans(c + 1, i + 1), b.trans(c, i), "trans", c + 1, i + 1);
        same(reflect(c + 1, i + 1), b.reflect(c, i), "reflect", c + 1, i + 1);
        if (t.solar) {
          same(trans_0(c + 1, i + 1), b.trans_0(c, i), "trans_0", c + 1, i + 1);
          same(sc(c + 1, i + 1, 1), b.s1(c, i), "source_coeff_1", c + 1, i + 1);
          same(sc(c + 1, i + 1, 2), b.s2(c, i), "source_coeff_2", c + 1, i + 1);
        } else {
          same(s_up(c + 1, i + 1), b.s1(c, i), "s_up", c + 1, i + 1);
          same(s_down(c + 1, i + 1), b.s2(c, i), "s_down", c + 1, i + 1);
        }
      }
    same.check();
  });
}

// ---------------------------------------------------------------------------------------------------------------------
// Solver of a column without cloud

void test_solver(const bool solar, const int method, const bool orog, const bool orog_fix, const int nl) {
  INFO("solar " << solar << ", i_scatter_method " << method << ", slope " << orog << orog_fix << ", layers " << nl);
  const int nc = 150;
  Random r(12);
  auto tr = real2(nc, 1, nl), re = tr, t0 = tr, su = tr, sd = tr, ke = tr, dir = tr;
  auto sc = real3(nc, 1, nl, 1, 2);
  auto inc = real1(1, nc), ad = inc, as = inc, dps = inc;
  strbound bound;
  bound.orog_corr.allocate(1, nc);
  for (int l = 1; l <= nc; ++l) {
    inc(l) = r.uniform(0.0, 500.0);
    ad(l) = l % 9 == 0 ? 0.0 : r.uniform();
    as(l) = r.uniform();
    dps(l) = r.uniform(-20.0, 20.0);
    bound.orog_corr(l) = r.uniform(0.3, 2.0);
    for (int i = 1; i <= nl; ++i) {
      tr(l, i) = l % 10 == 0 ? 0.0 : r.uniform();
      re(l, i) = (1.0 - tr(l, i)) * r.uniform();
      t0(l, i) = r.uniform();
      ke(l, i) = r.uniform(0.2, 1.0);
      su(l, i) = r.uniform(-1.0, 1.0);
      sd(l, i) = r.uniform(-1.0, 1.0);
      sc(l, i, 1) = r.uniform(-0.5, 1.0);
      sc(l, i, 2) = r.uniform(-0.5, 1.0);
    }
  }
  int ierr = 0;
  strctrl control = control_of(solar);
  control.l_orog = orog;
  control.l_orog_fix = orog_fix;
  strsphgeo sph;
  auto direct = real2(nc, 0, nl), total = real2(nc, 1, 2 * nl + 2);
  auto s_up = su, s_down = sd;
  column_solver(ierr, control, bound, sph.common, sph.clear, nc, nl, method, pcf::ip_solver_homogen_direct, tr.p, re.p, dir.p, t0.p, sc.p, control.isolir,
                inc.p, inc.p, s_down.p, s_up.p, ad.p, as.p, dps.p, true, ke.p, direct.p, total.p, nc, nl, 2);

  on_each_space([&](const auto& launch) {
    Memory m;
    rd::Band b = band(nc, nl, solar);
    b.n_term = 1;
    b.orog = orog;
    b.orog_fix = orog_fix;
    b.term_scatter = m.ints({method});
    for (rd::D* a : {&b.trans, &b.reflect, &b.trans_0, &b.s1, &b.s2, &b.adjust, &b.w_beta, &b.w_gamma, &b.w_h, &b.w_s_up, &b.w_s_down}) *a = m.arr(nc, nl);
    for (rd::D* a : {&b.inc_down, &b.alb_diff, &b.alb_dir, &b.d_planck_surf, &b.orog_corr}) *a = m.arr(nc, 1);
    b.total_clear = m.arr(nc, 2 * nl + 2);
    b.direct_clear = m.arr(nc, nl + 1);
    for (int c = 0; c < nc; ++c) {
      b.inc_down(c) = inc(c + 1);
      b.alb_diff(c) = ad(c + 1);
      b.alb_dir(c) = as(c + 1);
      b.d_planck_surf(c) = dps(c + 1);
      b.orog_corr(c) = bound.orog_corr(c + 1);
      for (int i = 0; i < nl; ++i) {
        b.trans(c, i) = tr(c + 1, i + 1);
        b.reflect(c, i) = re(c + 1, i + 1);
        b.trans_0(c, i) = t0(c + 1, i + 1);
        b.adjust(c, i) = ke(c + 1, i + 1);
        b.s1(c, i) = solar ? sc(c + 1, i + 1, 1) : su(c + 1, i + 1);
        b.s2(c, i) = solar ? sc(c + 1, i + 1, 2) : sd(c + 1, i + 1);
      }
    }
    launch(rd::ClearSolve{b}, nc);
    Compare same;
    for (int c = 0; c < nc; ++c) {
      for (int k = 1; k <= 2 * nl + 2; ++k) same(total(c + 1, k), b.total_clear(c, k - 1), "flux_total", c + 1, k);
      if (solar)
        for (int i = 0; i <= nl; ++i) same(direct(c + 1, i), b.direct_clear(c, i), "flux_direct", c + 1, i);
    }
    same.check();
  });
}

// ---------------------------------------------------------------------------------------------------------------------
// Coupled clear and cloudy regions. The columns of a batch have their cloud tops in different layers; the host takes those with the
// same one together, as a segment.

// overlap coefficients that add up to one downwards and upwards, some of them 0 or 1
void random_overlap(Random& r, Fal<double, 3>& a) {
  for (int l = a.lbound(1); l <= a.ubound(1); ++l)
    for (int i = a.lbound(2); i <= a.ubound(2); ++i)
      for (int k = 0; k < 8; k += 4) {
        const auto x = [&] { const int q = r.integer(0, 5); return q == 0 ? 0.0 : q == 1 ? 1.0 : r.uniform(); };
        const double f = x(), c = x();
        a(l, i, k + 1) = f;        // free to free
        a(l, i, k + 3) = 1.0 - f;  // free to cloudy
        a(l, i, k + 4) = c;
        a(l, i, k + 2) = 1.0 - c;
      }
}

// Runs one of MixSolve's solvers on its own: it is given the coefficients and the sources.
struct SolverOnly {
  rd::MixSolve m;
  rd::D source;  // (c, 0): free, (c, 1): cloudy
  KOKKOS_INLINE_FUNCTION void operator()(const long c) const {
    const int ct = m.b.cloud_top[c] + 1;
    if (m.b.mode == rd::cloud_mix_app) m.app_scat(int(c), 0, ct);
    else m.hogan(int(c), 0, ct, source(int(c), 0), source(int(c), 1));
  }
};

void test_mix_solver(const bool app, const int nl) {
  INFO((app ? "mix_app_scat" : "solver_mix_direct_hogan") << ", layers " << nl);
  const int np = 40, nc = np * nl;  // np columns for each cloud top from 1 to nl
  on_each_space([&](const auto& launch) {
    Memory m;
    Random r(13);
    rd::Band b = band(nc, nl, false);
    b.n_term = 1;
    b.mode = app ? rd::cloud_mix_app : rd::cloud_mix_hogan;
    std::vector<int> top(static_cast<std::size_t>(nc));
    for (rd::D* a : {&b.trans, &b.reflect, &b.c_trans, &b.c_reflect, &b.w_beta, &b.w_gamma, &b.w_h, &b.w_s_up, &b.w_s_down, &b.x_beta, &b.x_gamma, &b.x_h,
                     &b.x_s_up, &b.x_s_down})
      *a = m.arr(nc, nl);
    b.overlap = m.arr(nc, nl + 1, rd::n_overlap);
    b.inc_down = m.arr(nc, 1);
    b.alb_diff = m.arr(nc, 1);
    b.d_planck_surf = m.arr(nc, 1);
    b.sub_total = m.arr(nc, 2 * nl + 2);
    const rd::D source = m.arr(nc, 2);
    std::vector<Fal<double, 2>> want;
    for (int ct = 1; ct <= nl; ++ct) {
      auto tf = real2(np, 1, nl), rf = tf, sdf = tf, suf = tf, tc = tf, rc = tf, sdc = tf, suc = tf;
      auto inc = real1(1, np), gf = inc, gc = inc, ad = inc;
      auto ov = real3(np, ct - 1, nl, 1, 8);
      random_overlap(r, ov);
      for (int l = 1; l <= np; ++l) {
        const int c = (ct - 1) * np + l - 1;
        top[std::size_t(c)] = ct - 1;
        inc(l) = b.inc_down(c) = r.uniform(-300.0, 300.0);
        ad(l) = b.alb_diff(c) = r.uniform();
        gf(l) = source(c, 0) = r.uniform(-20.0, 20.0);
        gc(l) = source(c, 1) = r.uniform(-20.0, 20.0);
        b.d_planck_surf(c) = gf(l);  // (mix_app_scat's source_ground)
        for (int i = 1; i <= nl; ++i) {
          tf(l, i) = b.trans(c, i - 1) = r.uniform();
          rf(l, i) = b.reflect(c, i - 1) = (1.0 - tf(l, i)) * r.uniform();
          sdf(l, i) = b.w_s_down(c, i - 1) = r.uniform(-1.0, 1.0);
          suf(l, i) = b.w_s_up(c, i - 1) = r.uniform(-1.0, 1.0);
          if (i < ct) continue;  // (the kernel must not look at the cloudy region above the cloud top: NaN there)
          tc(l, i) = b.c_trans(c, i - 1) = r.uniform();
          rc(l, i) = b.c_reflect(c, i - 1) = (1.0 - tc(l, i)) * r.uniform();
          sdc(l, i) = b.x_s_down(c, i - 1) = r.uniform(-1.0, 1.0);
          suc(l, i) = b.x_s_up(c, i - 1) = r.uniform(-1.0, 1.0);
        }
        for (int k = 1; k <= 8; ++k)
          for (int i = ct - 1; i <= nl; ++i) b.overlap(c, i, k - 1) = ov(l, i, k);
      }
      // mix_column's choice of the overlap coefficients (k_clr = 1)
      const auto v = [&](const int k) { return &ov(1, ct - 1, k); };
      auto total = real2(np, 1, 2 * nl + 2);
      if (app)
        mix_app_scat(np, nl, ct, tf.p, rf.p, sdf.p, suf.p, tc.p, rc.p, sdc.p, suc.p, v(1), v(3), v(2), v(4), v(5), v(6), v(7), v(8), inc.p, gf.p, ad.p, total.p,
                     np, nl, ct);
      else
        solver_mix_direct_hogan(np, nl, ct, tf.p, rf.p, sdf.p, suf.p, tc.p, rc.p, sdc.p, suc.p, v(1), v(3), v(2), v(4), v(5), v(6), v(7), v(8), inc.p, gf.p,
                                gc.p, ad.p, total.p, np, nl, ct);
      want.push_back(total);
    }
    b.cloud_top = m.ints(top);
    launch(SolverOnly{rd::MixSolve{b}, source}, nc);
    Compare same;
    for (int ct = 1; ct <= nl; ++ct)
      for (int l = 1; l <= np; ++l)
        for (int k = 1; k <= 2 * nl + 2; ++k) same(want[std::size_t(ct - 1)](l, k), b.sub_total((ct - 1) * np + l - 1, k - 1), "flux_total(l, k), cloud top", l, k, ct);
    same.check();
  });
}

// mix_column from the optical properties: ClearLayer, ClearSolve (the clear-sky fluxes), MixLayer, MixSolve.
struct MixCase {
  bool solar;
  int method;
  bool app, orog;
  int frac;  // 0: some points of the cloudy layers without cloud, 1: every layer overcast, 2: no cloud at all below the cloud top
};

void test_mix_column(const MixCase& t, const int nl) {
  INFO("solar " << t.solar << ", i_scatter_method " << t.method << ", app_scat " << t.app << ", slope " << t.orog << ", cloud " << t.frac << ", layers " << nl);
  const int np = 12, nc = np * nl, n_type = 2;
  on_each_space([&](const auto& launch) {
    Memory m;
    Random r(14);
    rd::Band b = band(nc, nl, t.solar);
    b.n_term = b.n_sub = 1;
    b.n_type = n_type;
    b.mode = t.app ? rd::cloud_mix_app : rd::cloud_mix_hogan;
    b.orog = t.orog;
    b.term_scatter = m.ints({t.method});
    b.sub_term = m.ints({0});
    b.cloudy = m.ints(std::vector<int>(static_cast<std::size_t>(nc), 1));
    std::vector<int> top(static_cast<std::size_t>(nc));
    for (rd::D* a : {&b.mass,    &b.k_grey_tot, &b.k_ext_scat,  &b.k_major,   &b.forward,  &b.asym,     &b.diff_planck, &b.diff_planck_2, &b.trans,
                     &b.reflect, &b.s1,         &b.s2,          &b.trans_0,   &b.c_trans,  &b.c_reflect, &b.c_s1,       &b.c_s2,          &b.c_trans_0,
                     &b.w_beta,  &b.w_gamma,    &b.w_h,         &b.w_s_up,    &b.w_s_down, &b.x_beta,   &b.x_gamma,     &b.x_h,           &b.x_s_up,
                     &b.x_s_down, &b.adjust,    &b.w_cloud,     &b.w_free})
      *a = m.arr(nc, nl);
    for (rd::D* a : {&b.t_grey_tot, &b.t_ext_scat, &b.t_asym, &b.t_forward, &b.frac_cloud}) *a = m.arr(nc, nl, n_type);
    for (rd::D* a : {&b.sec_0, &b.orog_corr, &b.inc_down, &b.d_planck_surf, &b.alb_diff, &b.alb_dir}) *a = m.arr(nc, 1);
    b.overlap = m.arr(nc, nl + 1, rd::n_overlap);
    b.sub_total = m.arr(nc, 2 * nl + 2);
    b.total_clear = m.arr(nc, 2 * nl + 2);
    b.sub_direct = m.arr(nc, nl + 1);
    b.direct_clear = m.arr(nc, nl + 1);
    struct Want {
      Fal<double, 2> total, direct, total_clear, direct_clear;
    };
    std::vector<Want> want;
    for (int ct = 1; ct <= nl; ++ct) {
      const int clr = std::max(ct - 1, 1);
      str_ss_prop ss;
      ss.phase_fnc_clr.allocate(1, np, 1, clr, 1, 1);
      ss.phase_fnc.allocate(1, np, ct, nl, 1, 1, 0, n_type);
      for (auto* a : {&ss.k_grey_tot_clr, &ss.k_ext_scat_clr, &ss.forward_scatter_clr, &ss.tau_clr, &ss.omega_clr, &ss.tau_clr_dir}) a->allocate(1, np, 1, clr);
      for (auto* a : {&ss.k_grey_tot, &ss.k_ext_scat, &ss.forward_scatter, &ss.tau, &ss.omega, &ss.tau_dir}) a->allocate(1, np, ct, nl, 0, n_type);
      auto mass = real2(np, 1, nl), kgas = mass, ke = mass, dp = mass, dp2 = mass;
      auto w_cloud = real2(np, ct, nl), w_free = w_cloud;
      auto frac = real3(np, ct, nl, 1, n_type), ov = real3(np, ct - 1, nl, 1, 8);
      auto sec = real1(1, np), inc = sec, dps = sec, ad = sec, as = sec;
      strbound bound;
      bound.orog_corr.allocate(1, np);
      random_overlap(r, ov);
      for (int l = 1; l <= np; ++l) {
        const int c = (ct - 1) * np + l - 1;
        top[std::size_t(c)] = ct - 1;
        sec(l) = b.sec_0(c) = r.log_uniform(1.0, 20.0);
        inc(l) = b.inc_down(c) = r.uniform(0.0, 300.0);
        dps(l) = b.d_planck_surf(c) = t.solar ? 0.0 : r.uniform(-20.0, 20.0);
        ad(l) = b.alb_diff(c) = r.uniform();
        as(l) = b.alb_dir(c) = r.uniform();
        bound.orog_corr(l) = b.orog_corr(c) = r.uniform(0.3, 2.0);
        for (int k = 1; k <= 8; ++k)
          for (int i = ct - 1; i <= nl; ++i) b.overlap(c, i, k - 1) = ov(l, i, k);
        for (int i = 1; i <= nl; ++i) {
          mass(l, i) = b.mass(c, i - 1) = r.log_uniform(1.0, 1e4);
          kgas(l, i) = b.k_major(c, i - 1) = r.log_uniform(1e-12, 1e-1);
          ke(l, i) = b.adjust(c, i - 1) = r.uniform(0.2, 1.0);
          dp(l, i) = b.diff_planck(c, i - 1) = r.uniform(-10.0, 10.0);
          dp2(l, i) = b.diff_planck_2(c, i - 1) = r.uniform(-1.0, 1.0);
          const auto layer = [&](double& kg, double& ks, double& g, double& f) {
            kg = r.log_uniform(1e-10, 1e-1);
            ks = kg * r.uniform();
            g = r.uniform(0.0, 0.9);
            f = g * g;
          };
          if (i < ct) layer(ss.k_grey_tot_clr(l, i), ss.k_ext_scat_clr(l, i), ss.phase_fnc_clr(l, i, 1), ss.forward_scatter_clr(l, i));
          else
            for (int k = 0; k <= n_type; ++k) layer(ss.k_grey_tot(l, i, k), ss.k_ext_scat(l, i, k), ss.phase_fnc(l, i, 1, k), ss.forward_scatter(l, i, k));
          b.k_grey_tot(c, i - 1) = i < ct ? ss.k_grey_tot_clr(l, i) : ss.k_grey_tot(l, i, 0);
          b.k_ext_scat(c, i - 1) = i < ct ? ss.k_ext_scat_clr(l, i) : ss.k_ext_scat(l, i, 0);
          b.asym(c, i - 1) = i < ct ? ss.phase_fnc_clr(l, i, 1) : ss.phase_fnc(l, i, 1, 0);
          b.forward(c, i - 1) = i < ct ? ss.forward_scatter_clr(l, i) : ss.forward_scatter(l, i, 0);
          if (i < ct) continue;
          const bool cloud = t.frac == 1 || (t.frac == 0 && r.integer(0, 2) > 0);
          w_cloud(l, i) = b.w_cloud(c, i - 1) = !cloud ? 0.0 : t.frac == 1 ? 1.0 : r.uniform(0.001, 1.0);
          w_free(l, i) = b.w_free(c, i - 1) = 1.0 - w_cloud(l, i);
          const int which = r.integer(0, 2);  // water, ice or both
          const double water = !cloud || which == 1 ? 0.0 : which == 0 ? 1.0 : r.uniform();
          frac(l, i, 1) = b.frac_cloud(c, i - 1, 0) = water;
          frac(l, i, 2) = b.frac_cloud(c, i - 1, 1) = cloud ? 1.0 - water : 0.0;
          for (int k = 1; k <= n_type; ++k) {
            b.t_grey_tot(c, i - 1, k - 1) = ss.k_grey_tot(l, i, k);
            b.t_ext_scat(c, i - 1, k - 1) = ss.k_ext_scat(l, i, k);
            b.t_asym(c, i - 1, k - 1) = ss.phase_fnc(l, i, 1, k);
            b.t_forward(c, i - 1, k - 1) = ss.forward_scatter(l, i, k);
          }
        }
      }
      // host: monochromatic_radiance's preparation, then mix_column
      single_scattering(t.method, np, 1, ct - 1, mass.p, ss.k_grey_tot_clr.p, ss.k_ext_scat_clr.p, kgas.p, ss.tau_clr.p, ss.omega_clr.p, np, nl, 1, clr);
      rescale_tau_omega(np, 1, ct - 1, ss.tau_clr.p, ss.omega_clr.p, ss.forward_scatter_clr.p, np, clr, 1);
      for (int k = 0; k <= n_type; ++k) {
        single_scattering(t.method, np, ct, nl, mass.p, &ss.k_grey_tot(1, ct, k), &ss.k_ext_scat(1, ct, k), kgas.p, &ss.tau(1, ct, k), &ss.omega(1, ct, k), np,
                          nl, ct, nl);
        rescale_tau_omega(np, ct, nl, &ss.tau(1, ct, k), &ss.omega(1, ct, k), &ss.forward_scatter(1, ct, k), np, nl, ct);
      }
      int ierr = 0;
      strctrl control = control_of(t.solar);
      control.l_orog = t.orog;
      strsphgeo sph;
      sph.common.path_div.allocate(1, np, 1, nl);
      Want w{real2(np, 1, 2 * nl + 2), real2(np, 0, nl), real2(np, 1, 2 * nl + 2), real2(np, 0, nl)};
      mix_column(ierr, control, bound, np, nl, 1, control.i_2stream, t.app ? pcf::ip_solver_mix_app_scat : pcf::ip_solver_mix_direct_hogan, t.method, true, ke.p,
                 control.isolir, dp.p, control.l_ir_source_quad, dp2.p, inc.p, inc.p, sec.p, ad.p, as.p, dps.p, sph, ss, ct, n_type, frac.p, w_free.p,
                 w_cloud.p, ov.p, w.direct.p, w.total.p, true, pcf::ip_solver_homogen_direct, w.direct_clear.p, w.total_clear.p, np, nl, clr, ct, 1, 2, n_type, 8);
      want.push_back(w);
    }
    b.cloud_top = m.ints(top);
    launch(rd::ClearLayer{b}, long(nc) * nl);
    launch(rd::ClearSolve{b}, nc);
    launch(rd::MixLayer{b}, long(nc) * nl);
    launch(rd::MixSolve{b}, nc);
    Compare same;
    for (int ct = 1; ct <= nl; ++ct)
      for (int l = 1; l <= np; ++l) {
        const Want& w = want[std::size_t(ct - 1)];
        const int c = (ct - 1) * np + l - 1;
        for (int k = 1; k <= 2 * nl + 2; ++k) {
          same(w.total(l, k), b.sub_total(c, k - 1), "flux_total(l, k), cloud top", l, k, ct);
          same(w.total_clear(l, k), b.total_clear(c, k - 1), "flux_total_clear(l, k), cloud top", l, k, ct);
        }
        if (!t.solar) continue;
        for (int i = 0; i <= nl; ++i) {
          // (the clear-sky column of the host has l_orog_fix = false here, as the kernel's)
          same(w.direct(l, i), b.sub_direct(c, i), "flux_direct(l, i), cloud top", l, i, ct);
          same(w.direct_clear(l, i), b.direct_clear(c, i), "flux_direct_clear(l, i), cloud top", l, i, ct);
        }
      }
    same.check();
  });
}

// ---------------------------------------------------------------------------------------------------------------------
// The sums over the k-terms

void test_sums(const bool solar, const bool orog, const bool first) {
  INFO("solar " << solar << ", slope " << orog << ", first band " << first);
  const int nc = 60, nl = 5, n_term = 7, n_tile = 3;
  Random r(15);
  const int n_level = 2 * nl + 2;
  std::vector<Fal<double, 2>> total(n_term, real2(nc, 1, n_level)), clear = total, direct(n_term, real2(nc, 0, nl)), direct_clear = direct;
  std::vector<double> w(n_term);
  for (int t = 0; t < n_term; ++t) {
    const std::size_t q = std::size_t(t);
    w[q] = r.uniform();
    for (auto* a : {&total[q], &clear[q], &direct[q], &direct_clear[q]}) fill_with(*a, [&](int, int) { return r.uniform(-100.0, 400.0); });
  }
  strctrl control = control_of(solar);
  control.l_flux_div = true;
  control.l_orog = orog;
  strbound bound;
  bound.orog_corr.allocate(1, nc);
  for (int l = 1; l <= nc; ++l) bound.orog_corr(l) = r.uniform(0.3, 2.0);
  strspecdata sp;
  strsphgeo sph;
  strout out;
  for (auto* a : {&out.flux_up, &out.flux_down, &out.flux_direct, &out.flux_up_clear, &out.flux_down_clear, &out.flux_direct_clear}) a->allocate(1, nc, 0, nl, 1, 1);
  for (auto* a : {&out.flux_div, &out.flux_div_clear}) a->allocate(1, nc, 1, nl, 1, 1);
  out.flux_up_tile.allocate(1, nc, 1, n_tile, 1, 1);
  const auto random_fill = [&](Fal<double, 3>& a) { for (double& x : a.store) x = r.uniform(-1000.0, 1000.0); };
  for (auto* a : {&out.flux_up, &out.flux_down, &out.flux_direct, &out.flux_up_clear, &out.flux_down_clear, &out.flux_direct_clear, &out.flux_div,
                  &out.flux_div_clear, &out.flux_up_tile})
    random_fill(*a);
  auto rho = real3(nc, 1, 2, 1, n_tile);
  random_fill(rho);
  auto planck_tile = real2(nc, 1, n_tile);
  fill_with(planck_tile, [&](int, int) { return r.uniform(100.0, 400.0); });
  auto air = real1(1, nc);
  for (int l = 1; l <= nc; ++l) air(l) = r.uniform(100.0, 400.0);
  const strout before = out;

  // host
  Fal<lg, 1> initial, initial_tile;
  Fal<int, 1> iex_minor, list;
  initial.allocate(1, 1);
  initial_tile.allocate(1, 1);
  initial(1) = initial_tile(1) = first;
  iex_minor.allocate(1, 1);
  iex_minor(1) = 0;
  list.allocate(1, nc);
  for (int l = 1; l <= nc; ++l) list(l) = l;
  control.map_channel.allocate(1, 1);
  control.map_channel(1) = 1;
  auto none = real1(1, 1), ground = real1(1, nc);
  for (int t = 0; t < n_term; ++t) {
    const std::size_t q = std::size_t(t);
    augment_channel(control, sp, bound, out, initial.p, true, 1, nc, nl, 1, 1, w[q], direct[q].p, total[q].p, none.p, none.p, none.p, none.p, none.p,
                    direct_clear[q].p, clear[q].p, none.p, sph, none.p, none.p, nc, 1, 1, nl, 1, 1, 1);
    for (int l = 1; l <= nc; ++l) ground(l) = direct[q](l, nl);
    augment_tiled_radiance(control, sp, out, 1, t + 1, iex_minor.p, nc, n_tile, list.p, initial_tile.p, w[q], 0.0, 1.0, rho.p, ground.p,
                           &total[q](1, n_level), planck_tile.p, air.p, nc, nc, n_tile, 2, 1, 1);
  }

  struct Field {
    rd::SumKind kind;
    bool clear;
    Fal<double, 3> strout::*a;
  };
  std::vector<Field> fields = {{rd::sum_up, false, &strout::flux_up},           {rd::sum_down, false, &strout::flux_down},
                               {rd::sum_div, false, &strout::flux_div},         {rd::sum_up, true, &strout::flux_up_clear},
                               {rd::sum_down, true, &strout::flux_down_clear},  {rd::sum_div, true, &strout::flux_div_clear},
                               {solar ? rd::sum_tile_sw : rd::sum_tile_lw, false, &strout::flux_up_tile}};
  if (solar) {
    fields.push_back({rd::sum_direct, false, &strout::flux_direct});
    fields.push_back({rd::sum_direct, true, &strout::flux_direct_clear});
  }
  on_each_space([&](const auto& launch) {
    Memory m;
    rd::Band b = band(nc, nl, solar);
    b.n_term = n_term;
    b.orog = orog;
    b.orog_corr = m.arr(nc, 1);
    b.total = m.arr(nc, n_level, n_term);
    b.total_clear = m.arr(nc, n_level, n_term);
    b.direct = m.arr(nc, nl + 1, n_term);
    b.direct_clear = m.arr(nc, nl + 1, n_term);
    rd::Sums s;
    std::vector<int> row_field, row_level, kind, clear_flag;
    for (std::size_t f = 0; f < fields.size(); ++f) {
      kind.push_back(fields[f].kind);
      clear_flag.push_back(fields[f].clear);
      for (int i = 0; i < (before.*fields[f].a).ext[1]; ++i) {
        row_field.push_back(int(f));
        row_level.push_back(i);
      }
    }
    s.n_row = int(row_field.size());
    s.row_field = m.ints(row_field);
    s.row_level = m.ints(row_level);
    s.kind = m.ints(kind);
    s.clear = m.ints(clear_flag);
    s.first = m.ints(std::vector<int>(fields.size(), first));
    s.weight = m.ints(std::vector<int>(fields.size(), 0));
    s.w = m.reals(w);
    s.value = m.arr(nc, s.n_row);
    s.tile_diff = m.arr(nc, n_tile);
    s.tile_dir = m.arr(nc, n_tile);
    s.tile_planck = m.arr(nc, n_tile);
    s.air_planck = m.arr(nc, 1);
    const auto place = [&](const int row) {
      const Fa<double, 3>& a = before.*fields[std::size_t(row_field[std::size_t(row)])].a;
      return a.lbound(2) + row_level[std::size_t(row)];
    };
    for (int c = 0; c < nc; ++c) {
      const int l = c + 1;
      b.orog_corr(c) = bound.orog_corr(l);
      s.air_planck(c) = air(l);
      for (int k = 0; k < n_tile; ++k) {
        s.tile_diff(c, k) = rho(l, pcf::ip_surf_alb_diff, k + 1);
        s.tile_dir(c, k) = rho(l, pcf::ip_surf_alb_dir, k + 1);
        s.tile_planck(c, k) = planck_tile(l, k + 1);
      }
      for (int t = 0; t < n_term; ++t) {
        const std::size_t q = std::size_t(t);
        for (int k = 0; k < n_level; ++k) {
          b.total(c, k, t) = total[q](l, k + 1);
          b.total_clear(c, k, t) = clear[q](l, k + 1);
        }
        for (int i = 0; i <= nl; ++i) {
          b.direct(c, i, t) = direct[q](l, i);
          b.direct_clear(c, i, t) = direct_clear[q](l, i);
        }
      }
      for (int row = 0; row < s.n_row; ++row) s.value(c, row) = (before.*fields[std::size_t(row_field[std::size_t(row)])].a)(l, place(row), 1);
    }
    launch(rd::SumFields{b, s}, long(nc) * s.n_row);
    Compare same;
    for (int row = 0; row < s.n_row; ++row)
      for (int c = 0; c < nc; ++c)
        same((out.*fields[std::size_t(row_field[std::size_t(row)])].a)(c + 1, place(row), 1), s.value(c, row), "sum(l, level), field", c + 1, place(row),
             row_field[std::size_t(row)]);
    same.check();
  });
}

// ---------------------------------------------------------------------------------------------------------------------
// A made-up atmosphere and spectral file for radiance_calc: two bands, three gases (1 self-broadened and in the k-tables, 2 in the
// tables, 3 with a power law), and the clouds of McICA or of two regions in each layer.

constexpr int n_band = 2, n_tmp = 5, n_pre = 7, n_frac = 3, n_k = 4, n_gas = 3;

enum Clouds { no_cloud, mcica, mix_hogan, mix_app };

struct Options {
  bool solar = false;
  Clouds clouds = no_cloud;
  bool clear = true, bands = true, orog = false, rescale = true, cloud_diag = false;
  int scatter = pcf::ip_scatter_hybrid;  // lw: the band's method
};

void make_spectrum(strspecdata& sp, const Options& o) {
  Random r(21);
  auto& d = sp.dim;
  d.nd_type = 20;
  d.nd_band = n_band;
  d.nd_exclude = d.nd_continuum = d.nd_drop_type = d.nd_ice_type = d.nd_aerosol_species = d.nd_aerosol_mr = d.nd_humidity = d.nd_aod_wavel = 1;
  d.nd_phase_term = d.nd_mix = d.nd_band_mix_gas = d.nd_k_sub_band = d.nd_k_term_map = d.nd_sub_band_gas = d.nd_times = d.nd_cont = 1;
  d.nd_t_lookup_cont = d.nd_k_term_cont = d.nd_species_sb = d.nd_t_lookup_photol = d.nd_wl_lookup_photol = d.nd_t_lookup_gas = 1;
  d.nd_k_term = n_k;
  d.nd_species = n_gas;
  d.nd_scale_variable = 4;
  d.nd_thermal_coeff = 5;
  d.nd_cloud_parameter = 30;
  d.nd_tmp = n_tmp;
  d.nd_pre = n_pre;
  d.nd_gas_frac = n_frac;
  d.nd_sub_band_k = d.nd_sub_band = 2;
  d.nd_pathway = 0;
  allocate_spectrum(sp);
  sp.basic.n_band = n_band;
  auto& g = sp.gas;
  g.n_absorb = n_gas;
  g.n_absorb_sb = 1;
  g.n_gas_frac = n_frac;
  const int types[] = {1, 2, 3};  // H2O, CO2, O3
  for (int s = 1; s <= n_gas; ++s) g.type_absorb(s) = types[s - 1];
  g.l_self_broadening(1) = true;
  g.index_sb(1) = 1;
  fill(g.index_absorb, 1);
  fill(g.i_scat, int(pcf::ip_scatter_full));
  fill(g.i_scale_k, int(pcf::ip_scale_term));
  // band 1: gases 2 (4 k-terms), 1 (2), 3 (1); band 2: 1 (3), 3 (2)
  g.n_band_absorb(1) = 3;
  g.n_band_absorb(2) = 2;
  const int order1[] = {2, 1, 3}, order2[] = {1, 3};
  for (int j = 1; j <= 3; ++j) g.index_absorb(j, 1) = order1[j - 1];
  for (int j = 1; j <= 2; ++j) g.index_absorb(j, 2) = order2[j - 1];
  g.i_band_k(1, 2) = 4;
  g.i_band_k(1, 1) = 2;
  g.i_band_k(1, 3) = 1;
  g.i_band_k(2, 1) = 3;
  g.i_band_k(2, 3) = 2;
  for (int b = 1; b <= n_band; ++b) {
    g.i_scale_fnc(b, 1) = pcf::ip_scale_lookup;
    g.i_scale_fnc(b, 2) = pcf::ip_scale_lookup;
    g.i_scale_fnc(b, 3) = pcf::ip_scale_power_law;
    g.i_overlap(b) = pcf::ip_overlap_k_eqv_scl;
    for (int s = 1; s <= n_gas; ++s) {
      g.p_ref(s, b) = 5e4;
      g.t_ref(s, b) = 250.0;
      for (int k = 1; k <= n_k; ++k) {
        g.k(k, b, s) = r.log_uniform(1e-3, 1e2);
        g.w(k, b, s) = r.uniform(0.05, 0.5);
        for (int q = 1; q <= 4; ++q) g.scale(q, k, b, s) = r.uniform(0.1, 0.9);
        if (!o.solar && k == 2) g.i_scat(k, b, s) = pcf::ip_no_scatter_ext;
        if (!o.solar && k == 3) g.i_scat(k, b, s) = pcf::ip_no_scatter_abs;
      }
    }
  }
  fill(g.doppler_cor, 0.0);
  for (int j = 1; j <= n_pre; ++j) {
    g.p_lookup(j) = std::log(10.0 * std::pow(5.0, j - 1));  // 10 Pa to 1.6e5 Pa
    for (int t = 1; t <= n_tmp; ++t) g.t_lookup(t, j) = 170.0 + 30.0 * (t - 1) + j;
  }
  for (int f = 1; f <= n_frac; ++f) g.gf_lookup(f) = 0.02 * (f - 1);
  for (double& x : g.k_lookup.store) x = r.log_uniform(1e-3, 1e2);
  for (double& x : g.k_lookup_sb.store) x = r.log_uniform(1e-3, 1e2);
  g.k_lookup(2, 3, 1, 2, 1) = 0.0;
  fill(sp.cont.n_band_continuum, 0);
  sp.cont.index_water = 1;
  sp.rayleigh.i_rayleigh_scheme = pcf::ip_rayleigh_total;
  sp.planck.n_deg_fit = 4;
  sp.planck.t_ref_planck = 250.0;
  sp.photol.n_pathway = 0;
  for (int b = 1; b <= n_band; ++b) {
    sp.solar.solar_flux_band(b) = 0.3 * b;
    sp.solar.weight_blue(b) = b == 1 ? 0.7 : 0.0;
    sp.rayleigh.rayleigh_coeff(b) = 1e-5 * b;
    for (int j = 0; j <= 4; ++j) sp.planck.thermal_coeff(j, b) = r.uniform(1.0, 20.0);
    for (int k = 1; k <= n_k; ++k) {
      sp.map.n_sub_band_k(k, b) = b;  // (two sub-bands in band 2)
      for (int s = 1; s <= 2; ++s) {
        sp.map.list_sub_band_k(s, k, b) = s;
        sp.map.weight_sub_band_k(s, k, b) = r.uniform(0.0, 0.5);
      }
    }
  }
  fill(sp.var.wavelength_sub_band, 1e-6);
}

// One segment: everything radiance_calc is given. Built twice from the same seed, for the host and for the kernels.
struct SegmentSpec {
  int n_profile;
  int n_cloud_layer;  // 0: no cloud
  bool overcast = false;
};

struct Inputs {
  strctrl control;
  strdim dimen;
  stratm atm;
  strcld cld;
  straer aer;
  strbound bound;
  strout radout;
  strmcica mcica_data;
  int n_tile = 3;

  Inputs(strspecdata& sp, const Options& o, const SegmentSpec& s, const int nl, const std::uint64_t seed) {
    Random r(seed);
    const int np = s.n_profile;
    const bool cloudy = o.clouds != no_cloud && s.n_cloud_layer > 0, ir = !o.solar;
    control = control_of(o.solar);
    control.first_band = 1;
    control.last_band = n_band;
    control.l_gas = control.l_cont_gen = control.l_global_cloud_top = true;
    control.l_rayleigh = o.solar;
    control.l_rescale = o.rescale;
    control.n_order_forward = 2;
    control.l_mixing_ratio = true;
    control.n_channel = 1;
    control.i_gas_overlap = pcf::ip_overlap_k_eqv_scl;
    control.i_scatter_method = o.solar ? int(pcf::ip_scatter_full) : o.scatter;
    control.l_grey_single = control.i_scatter_method != pcf::ip_scatter_full;
    control.l_cloud = control.l_drop = control.l_ice = cloudy;
    control.i_cloud_representation = cloudy ? pcf::ip_cloud_combine_ice_water : pcf::ip_cloud_off;
    control.i_cloud = !cloudy ? pcf::ip_cloud_clear : o.clouds == mcica ? pcf::ip_cloud_mcica : pcf::ip_cloud_mix_max;
    control.i_inhom = cloudy && o.clouds == mcica ? pcf::ip_mcica : pcf::ip_homogeneous;
    control.i_solver = cloudy && o.clouds == mix_hogan ? pcf::ip_solver_mix_direct_hogan
                       : cloudy && o.clouds == mix_app ? pcf::ip_solver_mix_app_scat
                                                       : pcf::ip_solver_homogen_direct;
    control.i_solver_clear = pcf::ip_solver_homogen_direct;
    control.i_mcica_sampling = def_mcica::ip_mcica_optimal_sampling;
    control.l_tile = true;
    control.l_tile_emissivity = ir;
    control.l_clear = o.clear;
    control.l_orog = control.l_orog_fix = o.solar && o.orog;
    control.l_flux_div = control.l_orog;
    control.l_blue_flux_surf = o.solar;
    control.l_flux_down_band = control.l_flux_up_band = control.l_flux_div_band = o.bands;
    control.l_flux_direct_band = o.bands && o.solar;
    control.l_flux_down_clear_band = control.l_flux_up_clear_band = control.l_flux_div_clear_band = o.bands;
    control.l_flux_direct_clear_band = o.bands && o.solar;
    if (o.cloud_diag && cloudy) (o.solar ? control.l_cloud_extinction : control.l_cloud_absorptivity) = true;
    allocate_control(control, &sp, nullptr);
    allocate_control(control, nullptr, &n_tile);
    for (int b = 1; b <= n_band; ++b) {
      control.i_scatter_method_band(b) = control.i_scatter_method;
      control.i_gas_overlap_band(b) = pcf::ip_overlap_k_eqv_scl;
      control.map_channel(b) = 1;
      control.weight_band(b) = 1.0 - 0.1 * b;
      control.weight_diag(b) = 0.0;
    }
    mcica_data.n_subcol_gen = 6;
    mcica_data.n_subcol_req_optimal = mcica_data.n_subcol_req_single = 11;
    int k_cloud = s.n_cloud_layer;
    set_dimen(dimen, control, np, nl, &mcica_data, nullptr, &n_tile, &k_cloud, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
              nullptr, nullptr);
    allocate_atm(atm, dimen, sp);
    allocate_aer(aer, dimen, sp);
    allocate_aer_prsc(aer, dimen, sp);
    allocate_bound(bound, dimen, sp);
    allocate_cld(cld, dimen, sp);
    allocate_cld_prsc(cld, dimen, sp);
    aer.n_mode = 0;
    atm.n_profile = np;
    atm.n_layer = nl;
    atm.n_direction = atm.n_viewing_level = 1;
    for (int l = 1; l <= np; ++l) {
      for (int i = 1; i <= nl; ++i) {
        // inside the k-tables, on their grid points, and beyond their ends
        const int edge = r.integer(0, 9);
        const int j = r.integer(1, n_pre), q = r.integer(1, n_tmp);
        atm.p(l, i) = edge == 0 ? 1.0 : edge == 1 ? 1e6 : edge <= 4 ? std::exp(sp.gas.p_lookup(j)) : r.log_uniform(20.0, 1.2e5);
        atm.t(l, i) = edge == 5 ? 100.0 : edge == 6 ? 400.0 : edge == 2 || edge == 7 ? sp.gas.t_lookup(q, j) : r.uniform(180.0, 300.0);
        atm.mass(l, i) = r.uniform(50.0, 1500.0);
        atm.density(l, i) = r.uniform(0.01, 1.2);
        for (int g = 1; g <= n_gas; ++g) atm.gas_mix_ratio(l, i, g) = r.integer(0, 9) == 0 ? 0.0 : r.log_uniform(1e-8, 5e-2);
      }
      for (int i = 0; i <= nl; ++i) atm.t_level(l, i) = r.uniform(180.0, 300.0);
      bound.zen_0(l) = r.log_uniform(1.0, 30.0);
      bound.solar_irrad(l) = r.uniform(1.0, 1400.0);
      bound.t_ground(l) = r.uniform(220.0, 310.0);
      bound.orog_corr(l) = r.uniform(0.3, 1.8);
      for (int b = 1; b <= n_band; ++b)
        for (int k = 1; k <= 2; ++k) {
          bound.rho_alb(l, k, b) = r.uniform(0.0, 0.8);
          for (int t = 1; t <= n_tile; ++t) bound.rho_alb_tile(l, k, t, b) = r.uniform(0.0, 0.8);
        }
      bound.list_tile(l) = l;
      for (int t = 1; t <= n_tile; ++t) {
        bound.frac_tile(l, t) = t == 2 ? 0.0 : 0.5;
        bound.t_tile(l, t) = r.uniform(220.0, 310.0);
      }
    }
    bound.n_brdf_basis_fnc = 2;
    bound.n_point_tile = np;
    bound.n_tile = n_tile;
    cld.n_cloud_type = cloudy ? 2 : 0;
    cld.n_condensed = cloudy ? 2 : 0;
    cld.n_opt_level_drop_prsc = cld.n_opt_level_ice_prsc = cld.n_phase_term_drop_prsc = cld.n_phase_term_ice_prsc = 0;
    cld.dp_corr_strat = cld.dp_corr_conv = 1e4;
    if (cloudy) clouds(sp, s, nl, r);
  }
  Inputs(const Inputs&) = delete;
  Inputs& operator=(const Inputs&) = delete;

 private:
  void clouds(strspecdata& sp, const SegmentSpec& s, const int nl, Random& r) {
    const int np = s.n_profile, top = dimen.id_cloud_top;
    cld.type_condensed(1) = pcf::ip_clcmp_st_water;
    cld.type_condensed(2) = pcf::ip_clcmp_st_ice;
    cld.i_condensed_param(1) = pcf::ip_drop_pade_2;
    cld.i_condensed_param(2) = pcf::ip_ice_pade_2_phf;
    fill(cld.condensed_n_phf, 1);
    // Pade approximants with extinction, 1 - single scattering albedo and asymmetry in their ranges
    fill(cld.condensed_param_list, 0.0);
    for (int b = 1; b <= n_band; ++b)
      for (int k = 1; k <= 2; ++k) {
        cld.condensed_param_list(1, k, b) = r.uniform(20.0, 200.0);
        cld.condensed_param_list(4, k, b) = r.uniform(0.0, 1e4);
        cld.condensed_param_list(7, k, b) = r.uniform(0.01, 0.6);
        cld.condensed_param_list(12, k, b) = r.uniform(0.5, 0.95);
      }
    allocate_cld_mcica(cld, dimen, sp);
    for (int l = 1; l <= np; ++l) {
      bool any = false;
      for (int i = top; i <= nl; ++i) {
        const bool here = s.overcast || i == top + (l - 1) % (nl - top + 1) || r.integer(0, 2) > 0;
        any = any || here;
        cld.w_cloud(l, i) = !here ? 0.0 : s.overcast ? 1.0 : r.uniform(0.002, 1.0);
        const int which = r.integer(0, 2);
        const double water = which == 0 ? 0.0 : which == 1 ? 1.0 : r.uniform();
        cld.frac_cloud(l, i, 1) = here ? water : 0.0;
        cld.frac_cloud(l, i, 2) = here ? 1.0 - water : 0.0;
        for (int k = 1; k <= 2; ++k) {
          cld.condensed_mix_ratio(l, i, k) = here ? r.log_uniform(1e-7, 1e-3) : 0.0;
          cld.condensed_dim_char(l, i, k) = r.uniform(5e-6, 5e-5);
        }
        for (int q = 1; q <= dimen.nd_subcol_gen; ++q) {
          const double x = here && r.integer(0, 2) > 0 ? r.uniform(0.1, 3.0) : 0.0;
          cld.c_sub(l, i, q, 1) = x;
          cld.c_sub(l, i, q, 2) = x;
        }
      }
      cld.frac_cloudy(l) = !any ? 0.0 : s.overcast ? 1.0 : double(r.integer(0, dimen.nd_subcol_gen)) / dimen.nd_subcol_gen;
    }
    // sub-columns of the k-terms: the same in every segment, as from the McICA data
    Random same(5);
    int next = 1;
    fill(cld.subcol_k, 1);
    fill(cld.first_subcol_k, 1);
    for (int b = 1; b <= n_band; ++b) {
      const int n = sp.gas.i_band_k(b, sp.gas.index_absorb(1, b));
      for (int k = 1; k <= n; ++k) {
        cld.subcol_k(b, k) = same.integer(1, 3);
        cld.first_subcol_k(b, k) = next;
        next += cld.subcol_k(b, k);
        cld.first_subcol_k(b, k + 1) = next;
      }
    }
    for (int q = 1; q <= dimen.nd_subcol_req; ++q) cld.subcol_reorder(q) = same.integer(1, dimen.nd_subcol_gen);
  }
};

// Every field of radout that this path can write.
void compare_radout(const strout& h, const strout& k, const int segment, Compare& same) {
  const auto arrays = [&](const auto& a, const auto& b, const char* name) {
    REQUIRE(a.store.size() == b.store.size());
    for (std::size_t q = 0; q < a.store.size(); ++q) same(a.store[q], b.store[q], name, int(q), segment);
  };
#define FIELD(x) arrays(h.x, k.x, #x)
  FIELD(flux_direct);
  FIELD(flux_down);
  FIELD(flux_up);
  FIELD(flux_div);
  FIELD(flux_direct_clear);
  FIELD(flux_down_clear);
  FIELD(flux_up_clear);
  FIELD(flux_div_clear);
  FIELD(flux_up_tile);
  FIELD(flux_up_blue_tile);
  FIELD(flux_direct_blue_surf);
  FIELD(flux_down_blue_surf);
  FIELD(flux_up_blue_surf);
  FIELD(flux_direct_band);
  FIELD(flux_down_band);
  FIELD(flux_up_band);
  FIELD(flux_div_band);
  FIELD(flux_direct_clear_band);
  FIELD(flux_down_clear_band);
  FIELD(flux_up_clear_band);
  FIELD(flux_div_clear_band);
  FIELD(tot_cloud_cover);
  FIELD(cloud_absorptivity);
  FIELD(cloud_weight_absorptivity);
  FIELD(cloud_extinction);
  FIELD(cloud_weight_extinction);
#undef FIELD
}

// change(inputs, segment): a last change to the inputs of a segment, for both sides.
template <class Change>
void test_radiance(const Options& o, const int nl, const std::vector<SegmentSpec>& segments, const Change& change, const int on_host) {
  strspecdata sp;
  make_spectrum(sp, o);
  const auto make = [&](const int s) {
    auto in = std::make_unique<Inputs>(sp, o, segments[std::size_t(s)], nl, 100 + std::uint64_t(s));
    change(*in, s);
    return in;
  };
  const int n = int(segments.size());
  std::vector<std::unique_ptr<Inputs>> host;
  for (int s = 0; s < n; ++s) {
    host.push_back(make(s));
    Inputs& x = *host.back();
    radiance_calc(x.control, x.dimen, sp, x.atm, x.cld, x.aer, x.bound, x.radout);
  }
  // (the kernels of this path choose their own memory: no on_each_space)
  for (const bool kernels_on_host : {true, false}) {
    if (!kernels_on_host && !has_device) continue;
    INFO("kernels on " << (kernels_on_host ? "the host's threads" : "the device"));
    std::vector<std::unique_ptr<Inputs>> mine;
    std::vector<std::unique_ptr<rd::RadianceCalcDev>> calc;
    std::vector<rd::RadianceCalcDev*> tasks;
    for (int s = 0; s < n; ++s) {
      mine.push_back(make(s));
      Inputs& x = *mine.back();
      calc.push_back(std::make_unique<rd::RadianceCalcDev>(x.control, x.dimen, sp, x.atm, x.cld, x.aer, x.bound, x.radout));
      tasks.push_back(calc.back().get());
    }
    const rd::RunCounts count = rd::run_tasks(tasks, kernels_on_host);
    // the kernels must have done the work, not the fall-back
    CHECK(count.on_host == on_host);
    CHECK(count.on_device == n * n_band - on_host);
    Compare same;
    for (int s = 0; s < n; ++s) compare_radout(host[std::size_t(s)]->radout, mine[std::size_t(s)]->radout, s, same);
    same.check();
    // and the numbers must be numbers
    CHECK(std::isfinite(host[0]->radout.flux_up(1, 0, 1)));
    CHECK(std::isfinite(host[std::size_t(n - 1)]->radout.flux_down(1, nl, 1)));
  }
}

void test_radiance(const Options& o, const int nl, const std::vector<SegmentSpec>& segments) {
  test_radiance(o, nl, segments, [](Inputs&, int) {}, 0);
}

// segments of several columns: cloud from the top layer, in the lowest layer only, in the middle, none, everywhere
std::vector<SegmentSpec> all_arrangements(const int nl) {
  return {{5, nl}, {1, 1}, {7, std::max(1, nl / 2)}, {3, 0}, {4, nl, true}, {2, 1, true}, {33, std::max(1, nl - 1)}};
}

// ---- the gas tables: GasLayer against the values that radiance_calc's own statements leave in k_abs_layer
void test_gas(const bool solar) {
  INFO("solar " << solar);
  const int nl = 12, np = 60;
  Options o;
  o.solar = solar;
  strspecdata sp;
  make_spectrum(sp, o);
  Inputs in(sp, o, {np, 0}, nl, 31);
  rd::RadianceCalcDev rc(in.control, in.dimen, sp, in.atm, in.cld, in.aer, in.bound, in.radout);
  rc.begin();
  long on_edge = 0;
  for (int i = 1; i <= nl; ++i)
    for (int l = 1; l <= np; ++l) {
      // inter_pt_lookup must have left every point inside the tables
      REQUIRE(rc.jp(l, i) >= 1);
      REQUIRE(rc.jp(l, i) < n_pre);
      REQUIRE(rc.jt(l, i) >= 1);
      REQUIRE(rc.jt(l, i) < n_tmp);
      REQUIRE(rc.jtt(l, i) >= 1);
      REQUIRE(rc.jtt(l, i) < n_tmp);
      REQUIRE(rc.jgfp1(l, i, 1) <= n_frac);
      on_edge += rc.jp(l, i) == 1 || rc.jp(l, i) == n_pre - 1 || rc.jt(l, i) == 1 || rc.jt(l, i) == n_tmp - 1;
    }
  CHECK(on_edge > 0);
  for (int band_no = 1; band_no <= n_band; ++band_no) {
    INFO("band " << band_no);
    rc.gas_wanted = false;
    rc.band_setup(band_no);  // all the gases on the host
    REQUIRE(rc.pending);
    std::vector<int> species, k_term, sb, host, place;
    int n_host = 0;
    for (int j = 1; j <= sp.gas.n_band_absorb(band_no); ++j) {
      const int s = sp.gas.index_absorb(j, band_no);
      const bool table = sp.gas.i_scale_fnc(band_no, s) == pcf::ip_scale_lookup;
      for (int k = 1; k <= sp.gas.i_band_k(band_no, s); ++k) {
        species.push_back(s - 1);
        k_term.push_back(k - 1);
        sb.push_back(table && sp.gas.l_self_broadening(s) ? sp.gas.index_sb(s) - 1 : -1);
        host.push_back(table ? -1 : n_host++);
        place.push_back(j);
      }
    }
    const int nt = int(species.size());
    CHECK(n_host > 0);
    on_each_space([&](const auto& launch) {
      Memory m;
      const rd::Band b = band(np, nl, solar);
      rd::Gas g;
      g.n_tmp = n_tmp;
      g.n_pre = n_pre;
      g.n_frac = n_frac;
      g.n_k = n_k;
      g.n_table = long(n_tmp) * n_pre * n_k;
      g.n_table_sb = g.n_table * n_frac;
      g.table = m.reals(sp.gas.k_lookup.store) + g.n_table * n_gas * (band_no - 1);
      g.table_sb = m.reals(sp.gas.k_lookup_sb.store) + g.n_table_sb * (band_no - 1);
      g.term_species = m.ints(species);
      g.term_k = m.ints(k_term);
      g.term_sb = m.ints(sb);
      g.term_host = m.ints(host);
      g.k_host = m.arr(np, nl, n_host);
      for (rd::D* a : {&g.fac00, &g.fac01, &g.fac10, &g.fac11, &g.fgf}) *a = m.arr(np, nl);
      g.mix_ratio = m.arr(np, nl, n_gas);
      for (rd::Arr<int>* a : {&g.jp, &g.jt, &g.jtt, &g.jgf, &g.jgfp1}) *a = {m.get<int>(long(np) * nl, 0), np, nl};
      g.k = m.arr(np, nl, nt);
      for (int i = 1; i <= nl; ++i)
        for (int l = 1; l <= np; ++l) {
          const int c = l - 1, z = i - 1;
          g.fac00(c, z) = rc.fac00(l, i);
          g.fac01(c, z) = rc.fac01(l, i);
          g.fac10(c, z) = rc.fac10(l, i);
          g.fac11(c, z) = rc.fac11(l, i);
          g.fgf(c, z) = rc.fgf(l, i, 1);
          g.jp(c, z) = rc.jp(l, i) - 1;
          g.jt(c, z) = rc.jt(l, i) - 1;
          g.jtt(c, z) = rc.jtt(l, i) - 1;
          g.jgf(c, z) = rc.jgf(l, i, 1) - 1;
          g.jgfp1(c, z) = rc.jgfp1(l, i, 1) - 1;
          for (int s = 1; s <= n_gas; ++s) g.mix_ratio(c, z, s - 1) = in.atm.gas_mix_ratio(l, i, s);
          for (int t = 0; t < nt; ++t)
            if (host[std::size_t(t)] >= 0) g.k_host(c, z, host[std::size_t(t)]) = rc.k_abs_layer(l, i, k_term[std::size_t(t)] + 1, place[std::size_t(t)]);
        }
      launch(rd::GasLayer{b, g}, long(np) * nl * nt);
      Compare same;
      for (int t = 0; t < nt; ++t)
        for (int i = 1; i <= nl; ++i)
          for (int l = 1; l <= np; ++l)
            same(rc.k_abs_layer(l, i, k_term[std::size_t(t)] + 1, place[std::size_t(t)]), g.k(l - 1, i - 1, t), "k_abs_layer(l, i), term", l, i, t);
      same.check();
    });
  }
}

}  // namespace rad_device_test

using namespace rad_device_test;

TEST_CASE("rad_device: layer coefficients", "[rad_device]") {
  for (const bool rescale : {true, false}) {
    for (const int method : {pcf::ip_scatter_full, pcf::ip_scatter_approx}) test_layer({true, method, rescale, false, false});
    for (const int method : {pcf::ip_scatter_full, pcf::ip_scatter_approx, pcf::ip_no_scatter_abs, pcf::ip_no_scatter_ext})
      for (const bool quad : {true, false})
        for (const bool mix : {false, true}) test_layer({false, method, rescale, quad, mix});
  }
}

TEST_CASE("rad_device: solver of a column without cloud", "[rad_device]") {
  for (const int nl : {1, 2, 9}) {
    test_solver(false, pcf::ip_scatter_full, false, false, nl);
    test_solver(false, pcf::ip_no_scatter_ext, false, false, nl);
    test_solver(true, pcf::ip_scatter_full, false, false, nl);
    test_solver(true, pcf::ip_scatter_full, true, false, nl);
    test_solver(true, pcf::ip_scatter_full, true, true, nl);
  }
}

TEST_CASE("rad_device: solvers of clear and cloudy regions, every cloud top", "[rad_device]") {
  for (const int nl : {1, 2, 3, 8}) {
    test_mix_solver(false, nl);
    test_mix_solver(true, nl);
  }
}

TEST_CASE("rad_device: mix_column, every cloud top", "[rad_device]") {
  for (const int nl : {1, 2, 6})
    for (const int frac : {0, 1, 2}) {
      for (const int method : {pcf::ip_scatter_full, pcf::ip_no_scatter_abs, pcf::ip_no_scatter_ext}) test_mix_column({false, method, false, false, frac}, nl);
      test_mix_column({false, pcf::ip_scatter_approx, true, false, frac}, nl);
      test_mix_column({true, pcf::ip_scatter_full, false, false, frac}, nl);
      test_mix_column({true, pcf::ip_scatter_full, false, true, frac}, nl);
    }
}

TEST_CASE("rad_device: gas absorption from the k-tables, inside and at the edges", "[rad_device]") {
  test_gas(false);
  test_gas(true);
}

TEST_CASE("rad_device: sums over the k-terms", "[rad_device]") {
  for (const bool first : {true, false}) {
    test_sums(false, false, first);
    test_sums(true, false, first);
    test_sums(true, true, first);
  }
}

TEST_CASE("rad_device: radiance_calc, segments of several columns in one batch", "[rad_device]") {
  for (const bool solar : {false, true})
    for (const Clouds clouds : {no_cloud, mcica, mix_hogan, mix_app}) {
      if (solar && clouds == mix_app) continue;
      for (const int nl : {1, 2, 9}) {
        INFO("solar " << solar << ", clouds " << int(clouds) << ", layers " << nl);
        Options o;
        o.solar = solar;
        o.clouds = clouds;
        test_radiance(o, nl, all_arrangements(nl));
      }
      INFO("solar " << solar << ", clouds " << int(clouds) << ", other options");
      Options o;
      o.solar = solar;
      o.clouds = clouds;
      o.clear = false;
      o.bands = false;
      o.orog = true;
      test_radiance(o, 6, all_arrangements(6));
      o.clear = o.bands = true;
      o.cloud_diag = true;
      o.scatter = pcf::ip_scatter_full;
      test_radiance(o, 6, all_arrangements(6));
    }
}

TEST_CASE("rad_device: a segment that the kernels refuse goes to the host", "[rad_device]") {
  Options o;
  o.clouds = mcica;
  // the whole segment: an option of McICA that the kernels do not have
  test_radiance(o, 5, all_arrangements(5), [](Inputs& in, const int s) { if (s == 2) in.control.l_avg_phase_fnc = true; }, n_band);
  // after the preparation of the band has left the gases of the k-tables out: it has to be made again
  test_radiance(o, 5, all_arrangements(5), [](Inputs& in, const int s) { if (s == 1) in.control.l_photol_only(3) = true; }, n_band);
}
