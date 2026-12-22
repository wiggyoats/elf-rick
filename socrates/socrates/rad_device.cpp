#include "socrates/rad_device.hpp"

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

#include "socrates/modules/rad_pcf.hpp"
#include "socrates/rad_device_kernels.hpp"

namespace lfric::physics::rad_dev {

namespace {

using HostExec = Kokkos::DefaultHostExecutionSpace;
using DevExec = Kokkos::DefaultExecutionSpace;

bool env_on(const char* name) {
  const char* e = std::getenv(name);
  return e && *e && std::strcmp(e, "0") != 0;
}

template <class F>
void host_for(const char* name, const int n, const F& f) {
  Kokkos::parallel_for(name, Kokkos::RangePolicy<HostExec, Kokkos::Schedule<Kokkos::Dynamic>>(HostExec(), 0, n), [&](const int i) { f(i); });
  Kokkos::fence();
}

// ---------------------------------------------------------------------------------------------------------------------
// Memory: buffers that grow and are kept for the next call (never freed: the process ends soon after the last one). The
// arrays of a band are carved out of them.

#ifdef KOKKOS_ENABLE_CUDA
using StageSpace = Kokkos::CudaHostPinnedSpace;
#else
using StageSpace = Kokkos::HostSpace;
#endif

template <class T, class Exec>
class Buffer {
  static constexpr bool shared = std::is_same_v<Exec, HostExec>;  // the kernels run on the host: no second copy
  Kokkos::View<T*, StageSpace> h_;
  Kokkos::View<T*, typename Exec::memory_space> d_;
  std::size_t used_ = 0;
  bool staged_;

  void copy(const bool up, const std::size_t from, const std::size_t n) {
    if constexpr (!shared) {
      if (n == 0) return;
      const auto range = std::make_pair(from, from + n);
      if (up) Kokkos::deep_copy(Exec(), Kokkos::subview(d_, range), Kokkos::subview(h_, range));
      else Kokkos::deep_copy(Exec(), Kokkos::subview(h_, range), Kokkos::subview(d_, range));
    } else {
      (void)up; (void)from; (void)n;
    }
  }

 public:
  // staged: with a copy on the host
  explicit Buffer(const bool staged) : staged_(staged) {}
  void start(const std::size_t n) {
    used_ = 0;
    const std::size_t have = shared ? h_.extent(0) : d_.extent(0);
    if (n <= have) return;
    const std::size_t want = n + n / 4;
    if (shared || staged_) {
      h_ = {};
      h_ = Kokkos::View<T*, StageSpace>(Kokkos::view_alloc(Kokkos::WithoutInitializing, "rad_device_host"), want);
    }
    if constexpr (!shared) {
      d_ = {};
      d_ = Kokkos::View<T*, typename Exec::memory_space>(Kokkos::view_alloc(Kokkos::WithoutInitializing, "rad_device"), want);
    }
  }
  std::size_t take(const std::size_t n) {
    const std::size_t at = used_;
    used_ += n;
    if (used_ > (shared ? h_.extent(0) : d_.extent(0))) throw std::runtime_error("rad_device: buffer too small");
    return at;
  }
  T* host(const std::size_t at) { return h_.data() ? h_.data() + at : nullptr; }
  T* dev(const std::size_t at) {
    if constexpr (shared) return h_.data() + at;
    else return d_.data() + at;
  }
  void upload() { copy(true, 0, used_); }
  void download(const std::size_t n) { copy(false, 0, n); }
};

// An array in a Buffer: the host's view (h, to fill or read) and the kernels' (d).
struct Pair {
  D h, d;
};

// Hands out arrays of a buffer in two passes: the first adds up the sizes, the second takes the memory.
template <class Exec>
struct Carver {
  Buffer<double, Exec>& buf;
  bool counting = true;
  std::size_t total = 0;
  Pair get(const long nc, const long n2, const long n3) {
    const std::size_t n = std::size_t(nc) * std::size_t(n2) * std::size_t(n3);
    if (counting) {
      total += n;
      return {};
    }
    const std::size_t at = buf.take(n);
    return {D{buf.host(at), nc, n2}, D{buf.dev(at), nc, n2}};
  }
};
template <class Exec, class F>
void carve(Buffer<double, Exec>& buf, const F& f) {
  Carver<Exec> c{buf};
  f(c);
  buf.start(c.total);
  c.counting = false;
  f(c);
}

struct Timing {
  double setup = 0, stage = 0, kernels = 0, finish = 0, copy = 0;
};

// ---------------------------------------------------------------------------------------------------------------------

struct Task {
  RadianceCalcDev* rc = nullptr;
  int col0 = 0, n = 0;
  bool cloudy = false;
  std::string refused;  // why the device path does not take it (empty: it does)
};

// What the segments of a batch must have in common.
struct Common {
  bool set = false, cloud_set = false;
  int isolir = 0, n_layer = 0, i_2stream = 0;
  bool rescale = false, quad = false, orog = false, orog_fix = false;
  int n_type = 0, n_comp = 0, n_subcol = 0, n_subcol_req = 0;
  std::vector<int> type_comp, reorder;

  bool same(const Common& o) const {
    return isolir == o.isolir && n_layer == o.n_layer && i_2stream == o.i_2stream && rescale == o.rescale && quad == o.quad &&
           orog == o.orog && orog_fix == o.orog_fix;
  }
  bool same_cloud(const Common& o) const {
    return n_type == o.n_type && n_comp == o.n_comp && n_subcol == o.n_subcol && n_subcol_req == o.n_subcol_req &&
           type_comp == o.type_comp && reorder == o.reorder;
  }
};

// The options of a segment (after radiance_calc's preparation) against what the kernels support.
std::string check_segment(const RadianceCalcDev& r, Common& c, bool& cloudy) {
  using namespace rad_pcf;
  const strctrl& ctl = r.control;
  if (ctl.isolir != ip_solar && ctl.isolir != ip_infra_red) return "isolir";
  if (ctl.i_angular_integration != ip_two_stream) return "i_angular_integration";
  if (ctl.i_2stream != (ctl.isolir == ip_solar ? ip_pifm80 : ip_elsasser)) return "i_2stream";
  if (ctl.l_spherical_solar) return "l_spherical_solar";
  if (ctl.i_direct_tau == ip_direct_noscaling || ctl.i_direct_tau == ip_direct_csr_scaling) return "i_direct_tau";
  if (r.l_actinic) return "l_actinic";
  if (ctl.l_contrib_func || ctl.l_contrib_func_band) return "l_contrib_func";
  if (r.n_order_phase != 1) return "n_order_phase";
  if (r.atm.n_layer < 1 || r.atm.n_profile < 1) return "empty segment";
  if (r.dimen.nd_flux_profile < r.atm.n_profile) return "nd_flux_profile";
  c.set = true;
  c.isolir = ctl.isolir;
  c.n_layer = r.atm.n_layer;
  c.i_2stream = ctl.i_2stream;
  c.rescale = ctl.l_rescale;
  c.quad = ctl.l_ir_source_quad;
  c.orog = ctl.isolir == ip_solar && ctl.l_orog;
  c.orog_fix = ctl.l_orog_fix;
  cloudy = false;
  if (ctl.i_cloud == ip_cloud_clear) return ctl.l_cloud ? "l_cloud with ip_cloud_clear" : "";
  if (ctl.i_cloud != ip_cloud_mcica) return "i_cloud";
  if (!ctl.l_cloud) return "l_cloud";
  if (ctl.i_cloud_representation != ip_cloud_ice_water && ctl.i_cloud_representation != ip_cloud_combine_ice_water)
    return "i_cloud_representation";
  if (ctl.l_avg_phase_fnc) return "l_avg_phase_fnc";
  const strcld& cld = r.cld;
  cloudy = true;
  c.cloud_set = true;
  c.n_type = cld.n_cloud_type;
  c.n_comp = cld.n_condensed;
  c.n_subcol = r.dimen.nd_subcol_gen;
  c.n_subcol_req = r.dimen.nd_subcol_req;
  if (c.n_type < 1 || c.n_comp < 1 || c.n_subcol < 1 || c.n_subcol_req < 1) return "cloud sizes";
  // mcica_sample sets the properties of type i_cloud_type(k) for each component k in turn: the last one stays
  c.type_comp.assign(std::size_t(c.n_type), -1);
  for (int k = 1; k <= c.n_comp; ++k)
    if (r.l_cloud_cmp(k)) {
      const int t = r.i_cloud_type(k);
      if (t < 1 || t > c.n_type) return "i_cloud_type";
      c.type_comp[std::size_t(t - 1)] = k - 1;
    }
  for (const int m : c.type_comp)
    if (m < 0) return "a cloud type without component";
  c.reorder.resize(std::size_t(c.n_subcol_req));
  for (int s = 1; s <= c.n_subcol_req; ++s) {
    c.reorder[std::size_t(s - 1)] = cld.subcol_reorder(s);
    if (cld.subcol_reorder(s) < 1 || cld.subcol_reorder(s) > c.n_subcol) return "subcol_reorder";
  }
  // Only the points of i_cloud_profile get the properties of a sub-column: no other point may hold sub-column cloud.
  std::vector<char> listed(std::size_t(r.atm.n_profile) + 1);
  for (int i = r.n_cloud_top; i <= r.atm.n_layer; ++i) {
    std::fill(listed.begin(), listed.end(), char(0));
    for (int ll = 1; ll <= r.n_cloud_profile(i); ++ll) listed[std::size_t(r.i_cloud_profile(ll, i))] = 1;
    if (r.n_cloud_profile(i) == r.atm.n_profile) continue;
    for (int k = 1; k <= c.n_type; ++k)
      for (int s = 1; s <= c.n_subcol; ++s)
        for (int l = 1; l <= r.atm.n_profile; ++l)
          if (!listed[std::size_t(l)] && (cld.c_sub(l, i, s, k) * cld.frac_cloud(l, i, k)) > 0.0) return "sub-column cloud outside the cloud list";
  }
  return "";
}

// The k-terms of one band: the same for every segment.
struct Terms {
  int i_major = 0;
  std::vector<int> scatter, first_sub, sub_term, sub_index;
  std::vector<double> sub_inv;
  std::vector<int> minor, minor_first, minor_grey;  // minor: the gas's index in k_abs_layer
  std::vector<double> minor_weight;
  bool operator==(const Terms& o) const {
    return i_major == o.i_major && scatter == o.scatter && minor == o.minor && minor_first == o.minor_first && minor_grey == o.minor_grey &&
           minor_weight == o.minor_weight;
  }
  // (the sub-columns: only cloudy segments have them)
  bool same_subcolumns(const Terms& o) const {
    return first_sub == o.first_sub && sub_term == o.sub_term && sub_index == o.sub_index && sub_inv == o.sub_inv;
  }
};

std::string make_terms(const RadianceCalcDev& r, Terms& t) {
  using namespace rad_pcf;
  t = Terms();
  if (r.n_abs < 1) return "n_abs";
  t.i_major = r.index_abs(1);
  const int band_method = r.control.i_scatter_method_band(r.i_band);
  const int n_term = r.n_abs_esft(t.i_major);
  if (n_term < 1) return "no k-term";
  for (int iex = 1; iex <= n_term; ++iex) {
    int m = band_method == ip_scatter_hybrid ? r.i_scatter_method_term(iex, t.i_major) : band_method;
    if (m <= 0) m = ip_scatter_full;
    if (m != ip_scatter_full && m != ip_scatter_approx && m != ip_no_scatter_abs && m != ip_no_scatter_ext) return "scattering method";
    if (scatters(m)) {
      if (r.control.i_solver != ip_solver_homogen_direct) return "i_solver";
    } else if (r.control.isolir == ip_solar) {
      return "no scattering in the shortwave";
    }
    t.scatter.push_back(m);
  }
  t.minor_first.push_back(0);
  for (int j = 1; j <= r.n_abs; ++j) {
    const int a = r.index_abs(j);
    if (r.l_photol_only(a)) return "l_photol_only";
    if (j == 1) continue;
    const int n = r.n_abs_esft(a);
    t.minor.push_back(a);
    t.minor_grey.push_back(r.control.isolir == ip_infra_red && n == 1 && r.control.l_grey_single);
    for (int iex = 1; iex <= n; ++iex) t.minor_weight.push_back(r.w_abs_esft(iex, a));
    t.minor_first.push_back(int(t.minor_weight.size()));
  }
  return "";
}

// The sub-columns of the band's k-terms (mcica_sample), from the tables of a cloudy segment.
std::string add_subcolumns(const strcld& cld, const Common& c, const int i_band, Terms& t) {
  const int n_term = int(t.scatter.size());
  t.first_sub.assign(1, 0);
  for (int iex = 1; iex <= n_term; ++iex) {
    const int first = cld.first_subcol_k(i_band, iex), last = cld.first_subcol_k(i_band, iex + 1) - 1;
    if (first < 1 || last < first || last - first >= c.n_subcol_req) return "sub-columns of a k-term";
    for (int m = first; m <= last; ++m) {
      int index_subcol = m % c.n_subcol_req;
      if (index_subcol == 0) index_subcol = c.n_subcol_req;
      t.sub_term.push_back(iex - 1);
      t.sub_index.push_back(c.reorder[std::size_t(index_subcol - 1)] - 1);
    }
    t.sub_inv.push_back(1.0e+00 / cld.subcol_k(i_band, iex));
    t.first_sub.push_back(int(t.sub_term.size()));
  }
  return "";
}

template <class Exec, class Kernel>
void launch(const char* name, const Kernel& k, const long n) {
  if (n > 0) Kokkos::parallel_for(name, Kokkos::RangePolicy<Exec, Kokkos::IndexType<long>>(Exec(), 0, n), k);
}

template <class Exec>
class Engine {
  Buffer<double, Exec> fixed_{true}, in_{true}, work_{false}, out_{true};
  Buffer<int, Exec> itab_{true}, icol_{true};
  Common common_;
  Band base_;  // the arrays of the batch, without those of the band
  int nc_ = 0;
  bool any_clear_out_ = false;

 public:
  // The columns of the batch: sizes, the inputs that all the bands share, and the options.
  void start(std::vector<Task>& tasks) {
    common_ = Common();
    std::vector<Common> mine(tasks.size());
    host_for("rad_device_check", int(tasks.size()), [&](const int q) {
      Task& t = tasks[std::size_t(q)];
      t.refused = check_segment(*t.rc, mine[std::size_t(q)], t.cloudy);
    });
    nc_ = 0;
    any_clear_out_ = false;
    bool any_cloud = false;
    for (std::size_t q = 0; q < tasks.size(); ++q) {
      Task& t = tasks[q];
      if (!t.refused.empty()) continue;
      const Common& c = mine[q];
      if (!common_.set) {
        common_ = c;
      } else if (!common_.same(c)) {
        t.refused = "options differ between segments";
        continue;
      } else if (c.cloud_set && !common_.cloud_set) {
        common_ = c;
      } else if (c.cloud_set && !common_.same_cloud(c)) {
        t.refused = "cloud options differ between segments";
        continue;
      }
      any_cloud = any_cloud || t.cloudy;
      t.n = t.rc->atm.n_profile;
      t.col0 = nc_;
      nc_ += t.n;
    }
    if (nc_ == 0) return;
    const int nl = common_.n_layer;
    const bool solar = common_.isolir == rad_pcf::ip_solar;
    base_ = Band();
    base_.nc = nc_;
    base_.nl = nl;
    base_.solar = solar;
    base_.rescale = common_.rescale;
    base_.quad = common_.quad;
    base_.orog = common_.orog;
    base_.orog_fix = common_.orog_fix;
    base_.pifm80 = common_.i_2stream == rad_pcf::ip_pifm80;
    base_.temp_max = std::log((1.0 / std::numeric_limits<double>::epsilon()));
    base_.n_type = any_cloud ? common_.n_type : 0;
    base_.n_subcol = common_.n_subcol;
    Pair mass, sec_0, orog_corr, c_sub, frac_cloud, frac_cloudy;
    const long nc = nc_, n_type = base_.n_type;
    carve(fixed_, [&](auto& a) {
      mass = a.get(nc, nl, 1);
      sec_0 = a.get(nc, 1, solar ? 1 : 0);
      orog_corr = a.get(nc, 1, common_.orog ? 1 : 0);
      c_sub = a.get(nc, nl, n_type * common_.n_subcol);
      frac_cloud = a.get(nc, nl, n_type);
      frac_cloudy = a.get(nc, 1, any_cloud ? 1 : 0);
    });
    icol_.start(std::size_t(2 * nc));
    const std::size_t at_top = icol_.take(std::size_t(nc)), at_cloudy = icol_.take(std::size_t(nc));
    int* const top = icol_.host(at_top);
    int* const cloudy = icol_.host(at_cloudy);
    host_for("rad_device_stage_fixed", int(tasks.size()), [&](const int q) {
      const Task& t = tasks[std::size_t(q)];
      if (!t.refused.empty()) return;
      const RadianceCalcDev& r = *t.rc;
      const int c0 = t.col0 - 1;  // column of l is c0 + l
      for (int l = 1; l <= t.n; ++l) {
        top[c0 + l] = t.cloudy ? r.n_cloud_top - 1 : nl;
        cloudy[c0 + l] = t.cloudy;
        if (solar) sec_0.h(c0 + l) = r.bound.zen_0(l);
        if (common_.orog) orog_corr.h(c0 + l) = r.bound.orog_corr(l);
        if (any_cloud) frac_cloudy.h(c0 + l) = t.cloudy ? r.cld.frac_cloudy(l) : 0.0;
      }
      for (int i = 1; i <= nl; ++i)
        for (int l = 1; l <= t.n; ++l) mass.h(c0 + l, i - 1) = r.atm.mass(l, i);
      if (!t.cloudy) return;  // (the kernels do not look at the cloud of these columns)
      for (int k = 1; k <= common_.n_type; ++k) {
        for (int i = r.n_cloud_top; i <= nl; ++i)
          for (int l = 1; l <= t.n; ++l) frac_cloud.h(c0 + l, i - 1, k - 1) = r.cld.frac_cloud(l, i, k);
        for (int s = 1; s <= common_.n_subcol; ++s)
          for (int i = r.n_cloud_top; i <= nl; ++i)
            for (int l = 1; l <= t.n; ++l) c_sub.h(c0 + l, i - 1, (s - 1) + common_.n_subcol * (k - 1)) = r.cld.c_sub(l, i, s, k);
      }
    });
    fixed_.upload();
    icol_.upload();
    Kokkos::fence();
    base_.mass = mass.d;
    base_.sec_0 = sec_0.d;
    base_.orog_corr = orog_corr.d;
    base_.c_sub = c_sub.d;
    base_.frac_cloud = frac_cloud.d;
    base_.frac_cloudy = frac_cloudy.d;
    base_.cloud_top = icol_.dev(at_top);
    base_.cloudy = icol_.dev(at_cloudy);
  }

  // The k-terms of the band that the tasks have prepared (pending); sets staged and term_fluxes on those it takes.
  void solve(std::vector<Task>& tasks, const int i_band, Timing& tm) {
    Kokkos::Timer clock;
    Terms terms;
    bool have = false;
    std::vector<std::string> why(tasks.size());
    any_clear_out_ = false;
    for (std::size_t q = 0; q < tasks.size(); ++q) {
      Task& t = tasks[q];
      RadianceCalcDev& r = *t.rc;
      if (!r.pending) continue;
      why[q] = t.refused;
      if (!why[q].empty()) continue;
      Terms mine;
      why[q] = make_terms(r, mine);
      if (why[q].empty() && t.cloudy) why[q] = add_subcolumns(r.cld, common_, i_band, mine);
      if (!why[q].empty()) continue;
      if (have && !(terms == mine)) {
        why[q] = "k-terms differ between segments";
        continue;
      }
      if (t.cloudy && !terms.first_sub.empty() && !terms.same_subcolumns(mine)) {
        why[q] = "sub-columns differ between segments";
        continue;
      }
      if (!have || (t.cloudy && terms.first_sub.empty())) terms = mine;
      have = true;
      r.staged = true;
      any_clear_out_ = any_clear_out_ || r.l_clear_band;
    }
    for (std::size_t q = 0; q < tasks.size(); ++q)
      if (!why[q].empty() && env_on("LFRIC_RAD_DEVICE_REQUIRE"))
        throw std::runtime_error("rad_device: band " + std::to_string(i_band) + " needs the host code (" + why[q] + ") and LFRIC_RAD_DEVICE_REQUIRE is set");
    if (have) {
      if (terms.first_sub.empty()) {  // no cloudy segment in this band
        terms.first_sub.assign(terms.scatter.size() + 1, 0);
        terms.sub_inv.assign(terms.scatter.size(), 1.0);
      }
      kernels(tasks, terms, tm, clock);
    }
    clock.reset();
    host_for("rad_device_host_solve", int(tasks.size()), [&](const int q) {
      RadianceCalcDev& r = *tasks[std::size_t(q)].rc;
      if (r.pending && !r.staged) r.solve_host();
    });
    tm.finish += clock.seconds();
  }

 private:
  const int* put(const std::vector<int>& v) {
    const std::size_t at = itab_.take(v.size());
    std::copy(v.begin(), v.end(), itab_.host(at));
    return itab_.dev(at);
  }

  void kernels(std::vector<Task>& tasks, const Terms& terms, Timing& tm, Kokkos::Timer& clock) {
    using namespace rad_pcf;
    Band b = base_;
    const long nc = nc_, nl = common_.n_layer;
    const bool solar = b.solar, cloud = b.n_type > 0;
    const long n_term = long(terms.scatter.size()), n_minor = long(terms.minor.size()), n_mt = long(terms.minor_weight.size());
    const long n_sub = cloud ? long(terms.sub_term.size()) : 0, n_comp = cloud ? common_.n_comp : 0;
    const long n_level = 2 * nl + 2;
    b.n_term = int(n_term);
    b.n_minor = int(n_minor);
    b.n_minor_term = int(n_mt);
    b.n_sub = int(n_sub);

    itab_.start(terms.scatter.size() + terms.first_sub.size() + 2 * terms.sub_term.size() + terms.minor_first.size() + terms.minor_grey.size() +
                common_.type_comp.size() + 1);
    b.term_scatter = put(terms.scatter);
    b.term_first_sub = put(terms.first_sub);
    b.sub_term = put(terms.sub_term);
    b.sub_index = put(terms.sub_index);
    b.minor_first = put(terms.minor_first);
    b.minor_grey = put(terms.minor_grey);
    b.type_comp = put(common_.type_comp);

    Pair sub_inv, minor_weight, k_major, k_minor, k_grey_tot, k_ext_scat, asym, forward, asym_no_cloud, forward_no_cloud, ext_cmp, scat_cmp,
        asym_cmp, forward_cmp, diff_planck, diff_planck_2, inc_down, d_planck_surf, alb_diff, alb_dir;
    const long ir = solar ? 0 : 1, sw = solar ? 1 : 0, cl = cloud ? 1 : 0;
    carve(in_, [&](auto& a) {
      sub_inv = a.get(n_term, 1, 1);
      minor_weight = a.get(n_mt, 1, 1);
      inc_down = a.get(nc, 1, 1);
      d_planck_surf = a.get(nc, 1, ir);
      alb_diff = a.get(nc, 1, 1);
      alb_dir = a.get(nc, 1, sw);
      k_grey_tot = a.get(nc, nl, 1);
      k_ext_scat = a.get(nc, nl, 1);
      asym = a.get(nc, nl, 1);
      forward = a.get(nc, nl, 1);
      diff_planck = a.get(nc, nl, ir);
      diff_planck_2 = a.get(nc, nl, b.quad ? ir : 0);
      asym_no_cloud = a.get(nc, nl, cl);
      forward_no_cloud = a.get(nc, nl, cl);
      ext_cmp = a.get(nc, nl, n_comp);
      scat_cmp = a.get(nc, nl, n_comp);
      asym_cmp = a.get(nc, nl, n_comp);
      forward_cmp = a.get(nc, nl, n_comp);
      k_major = a.get(nc, nl, n_term);
      k_minor = a.get(nc, nl, n_mt);
    });
    std::copy(terms.sub_inv.begin(), terms.sub_inv.end(), sub_inv.h.p);
    std::copy(terms.minor_weight.begin(), terms.minor_weight.end(), minor_weight.h.p);

    host_for("rad_device_stage_band", int(tasks.size()), [&](const int q) {
      const Task& t = tasks[std::size_t(q)];
      const RadianceCalcDev& r = *t.rc;
      const int c0 = t.col0 - 1;
      if (!r.staged) {
        // columns the kernels still run over when their segment is solved by the host: harmless values
        if (!t.refused.empty()) return;  // (no columns)
        for (int l = 1; l <= t.n; ++l) {
          inc_down.h(c0 + l) = 0.0;
          alb_diff.h(c0 + l) = 0.0;
          if (solar) alb_dir.h(c0 + l) = 0.0;
          else d_planck_surf.h(c0 + l) = 0.0;
        }
        const auto zero = [&](const D& x, const long n3) {
          for (long k = 0; k < n3; ++k)
            for (int i = 0; i < nl; ++i)
              for (int l = 1; l <= t.n; ++l) x(c0 + l, i, int(k)) = 0.0;
        };
        for (const D& x : {k_grey_tot.h, k_ext_scat.h, asym.h, forward.h}) zero(x, 1);
        zero(diff_planck.h, ir);
        zero(diff_planck_2.h, b.quad ? ir : 0);
        zero(asym_no_cloud.h, cl);
        zero(forward_no_cloud.h, cl);
        for (const D& x : {ext_cmp.h, scat_cmp.h, asym_cmp.h, forward_cmp.h}) zero(x, n_comp);
        zero(k_major.h, n_term);
        zero(k_minor.h, n_mt);
        return;
      }
      const str_ss_prop& ss = r.ss_prop;
      const Fa<double, 3>& rho_alb = r.bound.rho_alb;
      const int band = r.i_band;
      for (int l = 1; l <= t.n; ++l) {
        alb_diff.h(c0 + l) = rho_alb(l, ip_surf_alb_diff, band);
        if (solar) {
          alb_dir.h(c0 + l) = rho_alb(l, ip_surf_alb_dir, band);
          inc_down.h(c0 + l) = r.solar_irrad_band(l) / r.bound.zen_0(l);
        } else {
          inc_down.h(c0 + l) = -r.planck.flux(l, 0);
          d_planck_surf.h(c0 + l) = r.planck.flux_ground(l) - r.planck.flux(l, int(nl));
        }
      }
      for (int i = 1; i <= nl; ++i) {
        const int i0 = i - 1;
        if (i < r.n_cloud_top) {
          for (int l = 1; l <= t.n; ++l) {
            k_grey_tot.h(c0 + l, i0) = ss.k_grey_tot_clr(l, i);
            k_ext_scat.h(c0 + l, i0) = ss.k_ext_scat_clr(l, i);
            asym.h(c0 + l, i0) = ss.phase_fnc_clr(l, i, 1);
            forward.h(c0 + l, i0) = ss.forward_scatter_clr(l, i);
          }
        } else {
          for (int l = 1; l <= t.n; ++l) {
            k_grey_tot.h(c0 + l, i0) = ss.k_grey_tot(l, i, 0);
            k_ext_scat.h(c0 + l, i0) = ss.k_ext_scat(l, i, 0);
            asym.h(c0 + l, i0) = ss.phase_fnc(l, i, 1, 0);
            forward.h(c0 + l, i0) = ss.forward_scatter(l, i, 0);
          }
        }
        if (!solar) {
          for (int l = 1; l <= t.n; ++l) diff_planck.h(c0 + l, i0) = r.planck.diff(l, i);
          if (b.quad)
            for (int l = 1; l <= t.n; ++l) diff_planck_2.h(c0 + l, i0) = r.planck.diff_2(l, i);
        }
      }
      if (t.cloudy) {
        for (int i = r.n_cloud_top; i <= nl; ++i)
          for (int l = 1; l <= t.n; ++l) {
            asym_no_cloud.h(c0 + l, i - 1) = ss.phase_fnc_no_cloud(l, i, 1);
            forward_no_cloud.h(c0 + l, i - 1) = ss.forward_scatter_no_cloud(l, i);
          }
        for (int k = 1; k <= n_comp; ++k)
          for (int i = r.n_cloud_top; i <= nl; ++i)
            for (int l = 1; l <= t.n; ++l) {
              ext_cmp.h(c0 + l, i - 1, k - 1) = ss.k_ext_tot_cloud_comp(l, i, k);
              scat_cmp.h(c0 + l, i - 1, k - 1) = ss.k_ext_scat_cloud_comp(l, i, k);
              asym_cmp.h(c0 + l, i - 1, k - 1) = ss.phase_fnc_cloud_comp(l, i, 1, k);
              forward_cmp.h(c0 + l, i - 1, k - 1) = ss.forward_scatter_cloud_comp(l, i, k);
            }
      }
      const auto gas = [&](const D& to, const int first, const int n, const int a) {
        for (int iex = 1; iex <= n; ++iex)
          for (int i = 1; i <= nl; ++i)
            for (int l = 1; l <= t.n; ++l) to(c0 + l, i - 1, first + iex - 1) = r.k_abs_layer(l, i, iex, a);
      };
      gas(k_major.h, 0, int(n_term), terms.i_major);
      for (std::size_t j = 0; j < terms.minor.size(); ++j)
        gas(k_minor.h, terms.minor_first[j], terms.minor_first[j + 1] - terms.minor_first[j], terms.minor[j]);
    });
    tm.stage += clock.seconds();
    clock.reset();

    b.term_sub_inv = sub_inv.d.p;
    b.minor_weight = minor_weight.d.p;
    b.k_major = k_major.d;
    b.k_minor = k_minor.d;
    b.k_grey_tot = k_grey_tot.d;
    b.k_ext_scat = k_ext_scat.d;
    b.asym = asym.d;
    b.forward = forward.d;
    b.asym_no_cloud = asym_no_cloud.d;
    b.forward_no_cloud = forward_no_cloud.d;
    b.ext_cmp = ext_cmp.d;
    b.scat_cmp = scat_cmp.d;
    b.asym_cmp = asym_cmp.d;
    b.forward_cmp = forward_cmp.d;
    b.diff_planck = diff_planck.d;
    b.diff_planck_2 = diff_planck_2.d;
    b.inc_down = inc_down.d;
    b.d_planck_surf = d_planck_surf.d;
    b.alb_diff = alb_diff.d;
    b.alb_dir = alb_dir.d;

    const long n_solve = std::max(n_term, n_sub);
    carve(work_, [&](auto& a) {
      b.m_trans = a.get(nc, nl, n_mt).d;
      b.m_source = a.get(nc, nl, ir * n_mt).d;
      b.m_sum = a.get(nc, nl, MinorColumn::n_work * n_minor).d;
      b.m_add = a.get(nc, nl, n_minor).d;
      b.m_flux = a.get(nc, nl + 1, sw * n_minor).d;
      b.adjust = a.get(nc, nl, sw).d;
      b.trans = a.get(nc, nl, n_term).d;
      b.reflect = a.get(nc, nl, n_term).d;
      b.s1 = a.get(nc, nl, n_term).d;
      b.s2 = a.get(nc, nl, n_term).d;
      b.trans_0 = a.get(nc, nl, sw * n_term).d;
      b.c_trans = a.get(nc, nl, n_sub).d;
      b.c_reflect = a.get(nc, nl, n_sub).d;
      b.c_s1 = a.get(nc, nl, n_sub).d;
      b.c_s2 = a.get(nc, nl, n_sub).d;
      b.c_trans_0 = a.get(nc, nl, sw * n_sub).d;
      b.w_beta = a.get(nc, nl, n_solve).d;
      b.w_gamma = a.get(nc, nl, n_solve).d;
      b.w_h = a.get(nc, nl, n_solve).d;
      b.w_s_up = a.get(nc, nl, sw * n_solve).d;
      b.w_s_down = a.get(nc, nl, sw * n_solve).d;
      b.sub_total = a.get(nc, n_level, n_sub).d;
      b.sub_direct = a.get(nc, nl + 1, sw * n_sub).d;
    });
    // (the clear-sky fluxes last: they are copied back only when they are needed)
    Pair total, direct, total_clear, direct_clear;
    const std::size_t n_all_sky = std::size_t(nc * (n_level + sw * (nl + 1)) * n_term);
    carve(out_, [&](auto& a) {
      total = a.get(nc, n_level, n_term);
      direct = a.get(nc, nl + 1, sw * n_term);
      total_clear = a.get(nc, n_level, n_term);
      direct_clear = a.get(nc, nl + 1, sw * n_term);
    });
    b.total = total.d;
    b.direct = direct.d;
    b.total_clear = total_clear.d;
    b.direct_clear = direct_clear.d;

    in_.upload();
    itab_.upload();
    launch<Exec>("rad_minor_layer", MinorLayer{b}, nc * nl * n_mt);
    launch<Exec>("rad_minor_column", MinorColumn{b}, nc * n_minor);
    launch<Exec>("rad_grey_layer", GreyLayer{b}, nc * nl);
    launch<Exec>("rad_clear_layer", ClearLayer{b}, nc * nl * n_term);
    launch<Exec>("rad_clear_solve", ClearSolve{b}, nc * n_term);
    launch<Exec>("rad_cloud_layer", CloudLayer{b}, nc * nl * n_sub);
    launch<Exec>("rad_cloud_solve", CloudSolve{b}, nc * n_sub);
    launch<Exec>("rad_combine", Combine{b}, nc * n_level * n_term);
    Kokkos::fence();
    tm.kernels += clock.seconds();
    clock.reset();
    out_.download(any_clear_out_ ? 2 * n_all_sky : n_all_sky);
    Kokkos::fence();
    tm.copy += clock.seconds();

    for (Task& t : tasks) {
      if (!t.rc->staged) continue;
      TermFluxes& f = t.rc->term_fluxes;
      f = TermFluxes();
      f.total = total.h.p;
      if (solar) f.direct = direct.h.p;
      if (t.rc->l_clear_band) {
        f.total_clear = total_clear.h.p;
        if (solar) f.direct_clear = direct_clear.h.p;
      }
      f.nc = nc;
      f.col0 = t.col0;
      f.n_profile = t.n;
      f.n_layer = int(nl);
    }
  }
};

template <class Exec>
Engine<Exec>& engine() {
  static auto* e = new Engine<Exec>;  // never freed: its views would outlive Kokkos
  return *e;
}

template <class Exec>
void run_batch(Segment* seg, const int n_seg, const std::function<void(Segment&, RunesDev&)>& begin, Timing& tm) {
  Kokkos::Timer clock;
  std::vector<std::unique_ptr<RunesDev>> state(static_cast<std::size_t>(n_seg));
  host_for("rad_device_begin", n_seg, [&](const int s) {
    state[std::size_t(s)] = std::make_unique<RunesDev>();
    begin(seg[s], *state[std::size_t(s)]);
    for (auto& rc : state[std::size_t(s)]->tasks) rc->begin();
  });
  std::vector<Task> tasks;
  for (auto& s : state)
    for (auto& rc : s->tasks) {
      Task t;
      t.rc = rc.get();
      tasks.push_back(t);
    }
  const int n_task = int(tasks.size());
  if (n_task > 0) {
    tm.setup += clock.seconds();
    clock.reset();
    Engine<Exec>& e = engine<Exec>();
    e.start(tasks);
    tm.stage += clock.seconds();
    const int first = tasks[0].rc->control.first_band, last = tasks[0].rc->control.last_band;
    for (const Task& t : tasks)
      if (t.rc->control.first_band != first || t.rc->control.last_band != last) throw std::runtime_error("rad_device: the segments differ in their bands");
    for (int i_band = first; i_band <= last; ++i_band) {
      clock.reset();
      host_for("rad_device_band_setup", n_task, [&](const int q) { tasks[std::size_t(q)].rc->band_setup(i_band); });
      tm.setup += clock.seconds();
      e.solve(tasks, i_band, tm);
      clock.reset();
      host_for("rad_device_band_finish", n_task, [&](const int q) { tasks[std::size_t(q)].rc->band_finish(); });
      tm.finish += clock.seconds();
    }
  }
  clock.reset();
  host_for("rad_device_end", n_seg, [&](const int s) {
    for (auto& rc : state[std::size_t(s)]->tasks) rc->end();
    state[std::size_t(s)]->end();
    state[std::size_t(s)].reset();
  });
  tm.finish += clock.seconds();
}

constexpr int segment_columns = 32;  // columns per segment (the results do not depend on it)

}  // namespace

bool enabled(const int i_cloud_representation, const int i_inhom) {
  static const bool on = env_on("LFRIC_RAD_DEVICE");
  if (!on) return false;
  using namespace rad_pcf;
  const bool ok = i_cloud_representation == ip_cloud_off ||
                  (i_inhom == ip_mcica && (i_cloud_representation == ip_cloud_ice_water || i_cloud_representation == ip_cloud_combine_ice_water));
  if (!ok && env_on("LFRIC_RAD_DEVICE_REQUIRE"))
    throw std::runtime_error("rad_device: the cloud options need the host code and LFRIC_RAD_DEVICE_REQUIRE is set");
  return ok;
}

std::vector<Segment> make_segments(const Fa<int, 1>& n_cloud_layer, const int n_layer, const std::function<bool(int)>& use) {
  std::vector<std::vector<int>> group(static_cast<std::size_t>(n_layer) + 1);
  for (int l = 1; l <= n_cloud_layer.ext[0]; ++l) {
    const int k = n_cloud_layer.at(l);
    if (k >= 0 && k <= n_layer && use(l)) group[std::size_t(k)].push_back(l);
  }
  std::vector<Segment> out;
  for (int k = 0; k <= n_layer; ++k) {
    const std::vector<int>& g = group[std::size_t(k)];
    for (std::size_t s = 0; s < g.size(); s += segment_columns) {
      const int n = int(std::min<std::size_t>(segment_columns, g.size() - s));
      Segment seg;
      seg.n_cloud_layer = k;
      seg.profile_list.allocate(1, n);
      for (int q = 1; q <= n; ++q) seg.profile_list(q) = g[s + std::size_t(q - 1)];
      out.push_back(std::move(seg));
    }
  }
  return out;
}

void run(std::vector<Segment>& segments, const std::function<void(Segment&, RunesDev&)>& begin) {
  static const bool on_host = std::string(std::getenv("LFRIC_RAD_DEVICE") ? std::getenv("LFRIC_RAD_DEVICE") : "") == "host";
  static const int max_columns = [] {
    const char* e = std::getenv("LFRIC_RAD_DEVICE_COLUMNS");
    const int n = e ? std::atoi(e) : 0;
    return n > 0 ? n : 2048;
  }();
  Timing tm;
  int n_columns = 0;
  for (std::size_t s = 0; s < segments.size();) {
    std::size_t e = s;
    int n = 0;
    while (e < segments.size() && (e == s || n + segments[e].profile_list.ext[0] <= max_columns)) n += segments[e++].profile_list.ext[0];
    if (on_host) run_batch<HostExec>(&segments[s], int(e - s), begin, tm);
    else run_batch<DevExec>(&segments[s], int(e - s), begin, tm);
    n_columns += n;
    s = e;
  }
  if (env_on("LFRIC_RAD_DEVICE_TIMING"))
    std::fprintf(stderr, "rad_device: %d columns, %zu segments: set-up %.4f s, staging %.4f s, copy in and kernels %.4f s, copy out %.4f s, sums and diagnostics %.4f s\n",
                 n_columns, segments.size(), tm.setup, tm.stage, tm.kernels, tm.copy, tm.finish);
}

}  // namespace lfric::physics::rad_dev
