#include "socrates/rad_device.hpp"

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

#include "socrates/modules/rad_pcf.hpp"
#include "socrates/rad_device_kernels.hpp"

namespace lfric::physics::rad_dev {

// The gases GasLayer has: interpolated in pressure and temperature, term by term, and not combined with a continuum.
bool RadianceCalcDev::gas_on_device(const int gas) const {
  using namespace rad_pcf;
  if (!gas_wanted || !control.l_gas) return false;
  if (i_gas_overlap != ip_overlap_k_eqv_scl && i_gas_overlap != ip_overlap_k_eqv && i_gas_overlap != ip_overlap_k_eqv_mod) return false;
  if (control.l_cont_gen && spectrum.contgen.n_band_cont(i_band) > 0) return false;
  if (control.l_photol_only(spectrum.gas.type_absorb(gas))) return false;
  return spectrum.gas.i_scale_k(i_band, gas) == ip_scale_term && spectrum.gas.i_scale_fnc(i_band, gas) == ip_scale_lookup;
}

bool RadianceCalcDev::gases_on_device() const {
  const int n = spectrum.gas.n_band_absorb(i_band);
  for (int j = 1; j <= n; ++j)
    if (!gas_on_device(spectrum.gas.index_absorb(j, i_band))) return false;
  return n > 0;
}

namespace {

using HostExec = Kokkos::DefaultHostExecutionSpace;
using DevExec = Kokkos::DefaultExecutionSpace;

bool env_on(const char* name) {
  const char* e = std::getenv(name);
  return e && *e && std::strcmp(e, "0") != 0;
}

// Waits for the kernels and stops when one was not launched (no device memory, say): Kokkos looks only in a debug build, and the
// kernel's outputs would stay unwritten without a word.
void fence_checked() {
  Kokkos::fence();
#ifdef KOKKOS_ENABLE_CUDA
  const cudaError_t err = cudaGetLastError();
  if (err != cudaSuccess) throw std::runtime_error(std::string("rad_device: CUDA kernel launch failed: ") + cudaGetErrorString(err));
#endif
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
  bool have_host_ = false;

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
  // on_host: whether this use needs the copy on the host (a staged buffer can do without it)
  void start(const std::size_t n, const bool on_host = true) {
    used_ = 0;
    have_host_ = shared || (staged_ && on_host);
    const std::size_t want = n + n / 4;
    if (have_host_ && n > h_.extent(0)) {
      h_ = {};
      h_ = Kokkos::View<T*, StageSpace>(Kokkos::view_alloc(Kokkos::WithoutInitializing, "rad_device_host"), want);
    }
    if constexpr (!shared) {
      if (n > d_.extent(0)) {
        d_ = {};
        d_ = Kokkos::View<T*, typename Exec::memory_space>(Kokkos::view_alloc(Kokkos::WithoutInitializing, "rad_device"), want);
      }
#ifdef KOKKOS_ENABLE_CUDA
      static const bool poison = std::getenv("LFRIC_POISON_SCRATCH") != nullptr;  // support/dev_arena.hpp
      if (poison && d_.extent(0) > 0 && cudaMemsetAsync(d_.data(), 0xff, d_.extent(0) * sizeof(T), Kokkos::DefaultExecutionSpace().cuda_stream()) != cudaSuccess)
        throw std::runtime_error("LFRIC_POISON_SCRATCH: memset");
#endif
    }
  }
  std::size_t take(const std::size_t n) {
    const std::size_t at = used_;
    used_ += n;
    if (used_ > (shared ? h_.extent(0) : d_.extent(0))) throw std::runtime_error("rad_device: buffer too small");
    return at;
  }
  T* host(const std::size_t at) { return have_host_ ? h_.data() + at : nullptr; }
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
void carve(Buffer<double, Exec>& buf, const F& f, const bool on_host = true) {
  Carver<Exec> c{buf};
  f(c);
  buf.start(c.total, on_host);
  c.counting = false;
  f(c);
}

struct Timing {
  RunCounts count;
  double setup = 0, stage = 0, kernels = 0, finish = 0, copy = 0, sums = 0;
};

// ---------------------------------------------------------------------------------------------------------------------

struct Task {
  RadianceCalcDev* rc = nullptr;
  int col0 = 0, n = 0;
  bool cloudy = false;
  std::string refused;  // why the device path does not take it (empty: it does)
  bool summed = false;  // this band's k-terms are added up on the device too
};

// What the segments of a batch must have in common.
struct Common {
  bool set = false, cloud_set = false;
  int isolir = 0, n_layer = 0, i_2stream = 0;
  bool rescale = false, quad = false, orog = false, orog_fix = false;
  int mode = cloud_mcica;
  int n_type = 0, n_comp = 0, n_subcol = 0, n_subcol_req = 0;  // (the last three: McICA only)
  std::vector<int> type_comp, reorder;

  bool same(const Common& o) const {
    return isolir == o.isolir && n_layer == o.n_layer && i_2stream == o.i_2stream && rescale == o.rescale && quad == o.quad &&
           orog == o.orog && orog_fix == o.orog_fix;
  }
  bool same_cloud(const Common& o) const {
    return mode == o.mode && n_type == o.n_type && n_comp == o.n_comp && n_subcol == o.n_subcol && n_subcol_req == o.n_subcol_req &&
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
  if (!ctl.l_cloud) return "l_cloud";
  if (ctl.i_cloud == ip_cloud_mix_max || ctl.i_cloud == ip_cloud_mix_random || (ctl.i_cloud == ip_cloud_part_corr && r.n_region == 2)) {
    // mix_column: the host has the optical properties of each cloud type and the overlap of the layers
    if (ctl.i_solver == ip_solver_mix_direct_hogan) c.mode = cloud_mix_hogan;
    else if (ctl.i_solver == ip_solver_mix_app_scat && ctl.isolir == ip_infra_red) c.mode = cloud_mix_app;
    else return "i_solver";
    if (r.k_clr != 1) return "k_clr";
    if (r.cld.n_cloud_type < 1 || r.dimen.nd_overlap_coeff < n_overlap) return "cloud sizes";
    cloudy = true;
    c.cloud_set = true;
    c.n_type = r.cld.n_cloud_type;
    return "";
  }
  if (ctl.i_cloud != ip_cloud_mcica) return "i_cloud";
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
  // [term, the major gas's first] as in Gas, and the gas's index in k_abs_layer
  std::vector<int> gas_species, gas_k, gas_sb, gas_host, gas_index;
  int n_gas_host = 0;
  std::vector<double> minor_weight;
  std::vector<double> sum_weight;  // [term + n_term * SumWeight]
  std::vector<int> first;          // [SumFirst]
  bool operator==(const Terms& o) const {
    return i_major == o.i_major && scatter == o.scatter && minor == o.minor && minor_first == o.minor_first && minor_grey == o.minor_grey &&
           minor_weight == o.minor_weight && sum_weight == o.sum_weight && first == o.first &&
           gas_species == o.gas_species && gas_sb == o.gas_sb && gas_host == o.gas_host;
  }
  // (the sub-columns: only cloudy segments have them)
  bool same_subcolumns(const Terms& o) const {
    return first_sub == o.first_sub && sub_term == o.sub_term && sub_index == o.sub_index && sub_inv == o.sub_inv;
  }
};

// The weights of the k-terms in the sums, and the flags that say whether a sum starts with this band.
enum SumWeight : int { weight_term, weight_channel, weight_blue, n_sum_weight };
enum SumFirst : int { first_channel, first_channel_tile, first_band, first_any, n_sum_first };

void make_weights(const RadianceCalcDev& r, Terms& t) {
  const int band = r.i_band, n_term = r.n_abs_esft(t.i_major), channel = r.control.map_channel(band);
  const double weight_sub_band_incr = r.control.weight_band(band);
  t.sum_weight.assign(std::size_t(n_term) * n_sum_weight, 0.0);
  for (int iex = 1; iex <= n_term; ++iex) {
    // solve_band_k_eqv_scl
    const double esft_weight = r.w_abs_esft(iex, t.i_major);
    const double weight_incr = r.control.weight_band(band) * esft_weight;
    // augment_radiance without l_map_sub_bands; iex_minor is zero there
    double weight_channel_incr = weight_incr;
    if (r.spectrum.map.n_sub_band_k(iex, band) > 1) {
      weight_channel_incr = 0.0;
      for (int s = 1; s <= r.spectrum.map.n_sub_band_k(iex, band); ++s)
        weight_channel_incr = weight_channel_incr + (weight_sub_band_incr * r.spectrum.map.weight_sub_band_k(s, iex, band));
    }
    const std::size_t q = std::size_t(iex - 1), n = std::size_t(n_term);
    t.sum_weight[q + n * weight_term] = weight_incr;
    t.sum_weight[q + n * weight_channel] = weight_channel_incr;
    if (r.control.l_blue_flux_surf) t.sum_weight[q + n * weight_blue] = r.spectrum.solar.weight_blue(band) * esft_weight;
  }
  t.first.assign(n_sum_first, 0);
  t.first[first_channel] = bool(r.l_initial_channel(channel));
  t.first[first_channel_tile] = bool(r.l_initial_channel_tile(channel));
  t.first[first_band] = bool(r.l_initial_band(band));
  t.first[first_any] = bool(r.l_initial);
}

// The sums of augment_radiance, augment_channel and augment_tiled_radiance that a two-stream, plane-parallel calculation
// without photolysis makes, and where each one is kept.
struct SumField {
  SumKind kind;
  bool clear;                               // of the clear-sky fluxes: only with l_clear, else set to zero at the start
  SumWeight weight;
  SumFirst first;
  Fal<double, 3> strout::*array = nullptr;  // (profile, level or tile, channel or band)
  Fal<double, 1> strout::*surface = nullptr;  // or (profile): the surface value
  bool (*has)(const strctrl&) = nullptr;    // the options that ask for it, apart from l_clear
};

bool solar(const strctrl& c) { return c.isolir == rad_pcf::ip_solar; }

const std::vector<SumField>& sum_fields() {
  using C = const strctrl&;
  using O = strout;
  static const std::vector<SumField> f = {
      // augment_channel
      {sum_div, false, weight_channel, first_channel, &O::flux_div, nullptr, [](C c) { return bool(c.l_flux_div); }},
      {sum_direct, false, weight_channel, first_channel, &O::flux_direct, nullptr, [](C c) { return solar(c); }},
      {sum_up, false, weight_channel, first_channel, &O::flux_up, nullptr, [](C) { return true; }},
      {sum_down, false, weight_channel, first_channel, &O::flux_down, nullptr, [](C) { return true; }},
      {sum_div, true, weight_channel, first_channel, &O::flux_div_clear, nullptr, [](C c) { return bool(c.l_flux_div); }},
      {sum_direct, true, weight_channel, first_channel, &O::flux_direct_clear, nullptr, [](C c) { return solar(c); }},
      {sum_up, true, weight_channel, first_channel, &O::flux_up_clear, nullptr, [](C) { return true; }},
      {sum_down, true, weight_channel, first_channel, &O::flux_down_clear, nullptr, [](C) { return true; }},
      // augment_radiance: surface fluxes of the blue band
      {sum_direct, false, weight_blue, first_any, nullptr, &O::flux_direct_blue_surf, [](C c) { return solar(c) && c.l_blue_flux_surf; }},
      {sum_up, false, weight_blue, first_any, nullptr, &O::flux_up_blue_surf, [](C c) { return solar(c) && c.l_blue_flux_surf; }},
      {sum_down, false, weight_blue, first_any, nullptr, &O::flux_down_blue_surf, [](C c) { return solar(c) && c.l_blue_flux_surf; }},
      // augment_radiance: fluxes of each band
      {sum_direct, false, weight_term, first_band, &O::flux_direct_band, nullptr, [](C c) { return bool(c.l_flux_direct_band); }},
      {sum_down, false, weight_term, first_band, &O::flux_down_band, nullptr, [](C c) { return bool(c.l_flux_down_band); }},
      {sum_up, false, weight_term, first_band, &O::flux_up_band, nullptr, [](C c) { return bool(c.l_flux_up_band); }},
      {sum_div, false, weight_term, first_band, &O::flux_div_band, nullptr, [](C c) { return bool(c.l_flux_div_band); }},
      {sum_direct, true, weight_term, first_band, &O::flux_direct_clear_band, nullptr,
       [](C c) { return c.l_flux_direct_clear_band || c.l_cloud_extinction || c.l_ls_cloud_extinction || c.l_cnv_cloud_extinction; }},
      {sum_down, true, weight_term, first_band, &O::flux_down_clear_band, nullptr, [](C c) { return bool(c.l_flux_down_clear_band); }},
      {sum_up, true, weight_term, first_band, &O::flux_up_clear_band, nullptr,
       [](C c) { return c.l_flux_up_clear_band || c.l_cloud_absorptivity || c.l_ls_cloud_absorptivity || c.l_cnv_cloud_absorptivity; }},
      {sum_div, true, weight_term, first_band, &O::flux_div_clear_band, nullptr, [](C c) { return bool(c.l_flux_div_clear_band); }},
      // augment_channel_tile (its channel weight is weight_incr)
      {sum_tile_lw, false, weight_term, first_channel_tile, &O::flux_up_tile, nullptr, [](C c) { return c.l_tile && !solar(c); }},
      {sum_tile_sw, false, weight_term, first_channel_tile, &O::flux_up_tile, nullptr, [](C c) { return c.l_tile && solar(c); }},
      {sum_tile_sw, false, weight_blue, first_channel_tile, &O::flux_up_blue_tile, nullptr,
       [](C c) { return c.l_tile && solar(c) && c.l_blue_flux_surf; }},
  };
  return f;
}

bool wants(const SumField& f, const RadianceCalcDev& r) { return f.has(r.control) && (!f.clear || r.l_clear_band); }

// The sums the kernels do not make (the host then adds the k-terms up, from their fluxes).
std::string check_sums(const RadianceCalcDev& r) {
  const strctrl& c = r.control;
  if (c.l_map_sub_bands) return "l_map_sub_bands";
  for (const SumField& f : sum_fields())  // (the host adds up a flux that the longwave does not set)
    if (!solar(c) && f.kind == sum_direct && wants(f, r)) return "direct flux in the longwave";
  if (c.l_tile) {
    if (r.bound.n_point_tile != r.atm.n_profile) return "n_point_tile";
    for (int l = 1; l <= r.atm.n_profile; ++l)
      if (r.bound.list_tile(l) != l) return "list_tile";
  }
  return "";
}

// Where a field of a segment is in its radout: the value of column l at level (tile) `level` of the sum, from 0.
struct FieldRef {
  Fa<double, 3> a;
  Fa<double, 1> s;
  int lo = 0, index = 0;
  bool surface = false;
  FieldRef(const SumField& f, const RadianceCalcDev& r) {
    if (f.surface) {
      surface = true;
      s = r.radout.*f.surface;
      return;
    }
    a = r.radout.*f.array;
    lo = a.lbound(2);
    index = f.first == first_band ? r.i_band : r.control.map_channel(r.i_band);
  }
  double& operator()(const int l, const int level) const { return surface ? s(l) : a(l, lo + level, index); }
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
      // the solver of a column without cloud, and of the clear-sky fluxes (check_segment has looked at mix_column's)
      const bool mix = r.control.l_cloud && r.control.i_cloud != ip_cloud_mcica;
      if ((mix ? r.control.i_solver_clear : r.control.i_solver) != ip_solver_homogen_direct) return "i_solver";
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
  make_weights(r, t);
  const auto add_gas = [&](const int a) {
    // (without generalised continua the gases are in k_abs_layer in the order of index_absorb: a is the gas's place in it)
    const int species = a <= r.spectrum.gas.n_band_absorb(r.i_band) ? r.spectrum.gas.index_absorb(a, r.i_band) : 0;
    const bool device = species > 0 && r.gas_on_device(species);
    for (int iex = 1; iex <= r.n_abs_esft(a); ++iex) {
      t.gas_species.push_back(species - 1);
      t.gas_k.push_back(iex - 1);
      t.gas_sb.push_back(device && r.spectrum.gas.l_self_broadening(species) ? r.spectrum.gas.index_sb(species) - 1 : -1);
      t.gas_host.push_back(device ? -1 : t.n_gas_host++);
      t.gas_index.push_back(a);
    }
  };
  add_gas(t.i_major);
  for (const int a : t.minor) add_gas(a);
  return "";
}

// The sub-columns of the band's k-terms (mcica_sample), from the tables of a cloudy segment. mix_column has one solution for each.
std::string add_subcolumns(const strcld& cld, const Common& c, const int i_band, Terms& t) {
  const int n_term = int(t.scatter.size());
  t.first_sub.assign(1, 0);
  if (c.mode != cloud_mcica) {
    for (int iex = 1; iex <= n_term; ++iex) {
      t.sub_term.push_back(iex - 1);
      t.sub_index.push_back(0);
      t.sub_inv.push_back(1.0);
      t.first_sub.push_back(iex);
    }
    return "";
  }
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

// The k-tables of a spectral file on the device. They are compared with the file's at each use: a new configuration may have
// other tables at the same address.
template <class Exec>
class KTables {
  Buffer<double, Exec> buf_{true};
  std::size_t n_ = 0, n_sb_ = 0;

 public:
  const double *table = nullptr, *table_sb = nullptr;
  void update(const strspecdata& s) {
    const std::size_t n = std::size_t(s.gas.k_lookup.size()), n_sb = s.gas.k_lookup_sb.allocated() ? std::size_t(s.gas.k_lookup_sb.size()) : 0;
    if (table && n == n_ && n_sb == n_sb_ && std::memcmp(buf_.host(0), s.gas.k_lookup.p, n * sizeof(double)) == 0 &&
        (n_sb == 0 || std::memcmp(buf_.host(n), s.gas.k_lookup_sb.p, n_sb * sizeof(double)) == 0))
      return;
    n_ = n;
    n_sb_ = n_sb;
    buf_.start(n + n_sb);
    buf_.take(n + n_sb);
    std::memcpy(buf_.host(0), s.gas.k_lookup.p, n * sizeof(double));
    if (n_sb) std::memcpy(buf_.host(n), s.gas.k_lookup_sb.p, n_sb * sizeof(double));
    buf_.upload();
    fence_checked();
    table = buf_.dev(0);
    table_sb = buf_.dev(n);
  }
};

template <class Exec>
class Engine {
  Buffer<double, Exec> fixed_{true}, in_{true}, work_{false}, out_{true}, sums_{true};
  Buffer<int, Exec> itab_{true}, icol_{true}, stab_{true};
  Common common_;
  Band base_;  // the arrays of the batch, without those of the band
  int nc_ = 0;
  bool any_clear_out_ = false;
  int n_tile_ = -1;
  Gas gas_;                                          // the batch's part: where its points lie in the tables
  bool gas_ready_ = false;
  const strspecdata* spectrum_ = nullptr;            // of the batch
  std::map<const strspecdata*, KTables<Exec>> tables_;  // of each spectral file

  static bool gas_on_host() {
    static const bool on = [] {
      const char* e = std::getenv("LFRIC_RAD_DEVICE_GAS");
      return e && std::strcmp(e, "host") == 0;
    }();
    return on;
  }

  // Whether radiance_calc has called inter_pt_lookup: the condition is its own.
  static bool has_lookup(const RadianceCalcDev& r) {
    const auto& g = r.spectrum.gas;
    bool lookup = false;
    for (int band = r.control.first_band; band <= r.control.last_band; ++band) {
      if (g.i_scale_fnc(band, 1) == rad_pcf::ip_scale_ses2) return false;
      for (int k = g.i_scale_fnc.lbound(2); k <= g.i_scale_fnc.ubound(2); ++k) lookup = lookup || g.i_scale_fnc(band, k) == rad_pcf::ip_scale_lookup;
    }
    return lookup && g.k_lookup.allocated();
  }

  static bool sums_on_host() {
    static const bool on = [] {
      const char* e = std::getenv("LFRIC_RAD_DEVICE_SUMS");
      return e && std::strcmp(e, "host") == 0;
    }();
    return on;
  }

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
    n_tile_ = -1;
    any_clear_out_ = false;
    bool any_cloud = false;
    const strspecdata* spectrum = nullptr;
    for (std::size_t q = 0; q < tasks.size(); ++q) {
      Task& t = tasks[q];
      if (!t.refused.empty()) continue;
      const Common& c = mine[q];
      if (spectrum && spectrum != &t.rc->spectrum) {
        t.refused = "spectral files differ between segments";
        continue;
      }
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
      spectrum = &t.rc->spectrum;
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
    base_.mode = common_.mode;
    const bool mix = any_cloud && common_.mode != cloud_mcica;
    Pair mass, sec_0, orog_corr, c_sub, frac_cloud, frac_cloudy, w_cloud, w_free, overlap;
    const long nc = nc_, n_type = base_.n_type;
    // the gases
    const RadianceCalcDev* first_task = nullptr;
    for (const Task& t : tasks)
      if (t.refused.empty() && !first_task) first_task = t.rc;
    spectrum_ = spectrum;
    gas_ready_ = !gas_on_host() && has_lookup(*first_task);
    for (const Task& t : tasks) t.rc->gas_wanted = gas_ready_ && t.refused.empty();
    const long n_species = gas_ready_ ? spectrum->gas.n_absorb : 0;
    const long n_sb = gas_ready_ && spectrum->gas.k_lookup_sb.allocated() ? spectrum->dim.nd_species_sb : 0;
    Pair fac00, fac01, fac10, fac11, fgf, mix_ratio;
    carve(fixed_, [&](auto& a) {
      mass = a.get(nc, nl, 1);
      sec_0 = a.get(nc, 1, solar ? 1 : 0);
      orog_corr = a.get(nc, 1, common_.orog ? 1 : 0);
      c_sub = a.get(nc, nl, n_type * common_.n_subcol);
      frac_cloud = a.get(nc, nl, n_type);
      frac_cloudy = a.get(nc, 1, any_cloud && !mix ? 1 : 0);
      w_cloud = a.get(nc, nl, mix ? 1 : 0);
      w_free = a.get(nc, nl, mix ? 1 : 0);
      overlap = a.get(nc, nl + 1, mix ? n_overlap : 0);
      const long gas = gas_ready_ ? 1 : 0;
      fac00 = a.get(nc, nl, gas);
      fac01 = a.get(nc, nl, gas);
      fac10 = a.get(nc, nl, gas);
      fac11 = a.get(nc, nl, gas);
      fgf = a.get(nc, nl, n_sb);
      mix_ratio = a.get(nc, nl, n_species);
    });
    // integers: two for each column, then where each point lies in the tables
    const std::size_t n_point = gas_ready_ ? std::size_t(nc * nl) : 0;
    icol_.start(std::size_t(2 * nc) + n_point * std::size_t(3 + 2 * n_sb));
    const std::size_t at_top = icol_.take(std::size_t(nc)), at_cloudy = icol_.take(std::size_t(nc));
    int* const top = icol_.host(at_top);
    int* const cloudy = icol_.host(at_cloudy);
    const std::size_t at_jp = icol_.take(n_point), at_jt = icol_.take(n_point), at_jtt = icol_.take(n_point);
    const std::size_t at_jgf = icol_.take(n_point * std::size_t(n_sb)), at_jgfp1 = icol_.take(n_point * std::size_t(n_sb));
    const auto host_int = [&](const std::size_t at) { return Arr<int>{icol_.host(at), nc, nl}; };
    const auto dev_int = [&](const std::size_t at) { return Arr<int>{icol_.dev(at), nc, nl}; };
    const Arr<int> jp = host_int(at_jp), jt = host_int(at_jt), jtt = host_int(at_jtt), jgf = host_int(at_jgf), jgfp1 = host_int(at_jgfp1);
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
        if (any_cloud && !mix) frac_cloudy.h(c0 + l) = t.cloudy ? r.cld.frac_cloudy(l) : 0.0;
      }
      for (int i = 1; i <= nl; ++i)
        for (int l = 1; l <= t.n; ++l) mass.h(c0 + l, i - 1) = r.atm.mass(l, i);
      if (gas_ready_) {
        for (int i = 1; i <= nl; ++i)
          for (int l = 1; l <= t.n; ++l) {
            const int c = c0 + l;
            fac00.h(c, i - 1) = r.fac00(l, i);
            fac01.h(c, i - 1) = r.fac01(l, i);
            fac10.h(c, i - 1) = r.fac10(l, i);
            fac11.h(c, i - 1) = r.fac11(l, i);
            jp(c, i - 1) = r.jp(l, i) - 1;
            jt(c, i - 1) = r.jt(l, i) - 1;
            jtt(c, i - 1) = r.jtt(l, i) - 1;
          }
        for (int s = 1; s <= n_sb; ++s)
          for (int i = 1; i <= nl; ++i)
            for (int l = 1; l <= t.n; ++l) {
              fgf.h(c0 + l, i - 1, s - 1) = r.fgf(l, i, s);
              jgf(c0 + l, i - 1, s - 1) = r.jgf(l, i, s) - 1;
              jgfp1(c0 + l, i - 1, s - 1) = r.jgfp1(l, i, s) - 1;
            }
        for (int s = 1; s <= n_species; ++s)
          for (int i = 1; i <= nl; ++i)
            for (int l = 1; l <= t.n; ++l) mix_ratio.h(c0 + l, i - 1, s - 1) = r.atm.gas_mix_ratio(l, i, s);
      }
      if (!t.cloudy) return;  // (the kernels do not look at the cloud of these columns)
      for (int k = 1; k <= common_.n_type; ++k) {
        for (int i = r.n_cloud_top; i <= nl; ++i)
          for (int l = 1; l <= t.n; ++l) frac_cloud.h(c0 + l, i - 1, k - 1) = r.cld.frac_cloud(l, i, k);
        // (McICA only: n_subcol is 0 otherwise)
        for (int s = 1; s <= common_.n_subcol; ++s)
          for (int i = r.n_cloud_top; i <= nl; ++i)
            for (int l = 1; l <= t.n; ++l) c_sub.h(c0 + l, i - 1, (s - 1) + common_.n_subcol * (k - 1)) = r.cld.c_sub(l, i, s, k);
      }
      if (!mix) return;
      for (int i = r.n_cloud_top; i <= nl; ++i)
        for (int l = 1; l <= t.n; ++l) {
          w_cloud.h(c0 + l, i - 1) = r.cld.w_cloud(l, i);
          w_free.h(c0 + l, i - 1) = r.w_free(l, i);
        }
      for (int m = 0; m < n_overlap; ++m)
        for (int i = r.n_cloud_top - 1; i <= nl; ++i)
          for (int l = 1; l <= t.n; ++l) overlap.h(c0 + l, i, m) = r.cloud_overlap(l, i, m + 1);
    });
    fixed_.upload();
    icol_.upload();
    fence_checked();
    base_.mass = mass.d;
    base_.sec_0 = sec_0.d;
    base_.orog_corr = orog_corr.d;
    base_.c_sub = c_sub.d;
    base_.frac_cloud = frac_cloud.d;
    base_.frac_cloudy = frac_cloudy.d;
    base_.w_cloud = w_cloud.d;
    base_.w_free = w_free.d;
    base_.overlap = overlap.d;
    base_.cloud_top = icol_.dev(at_top);
    base_.cloudy = icol_.dev(at_cloudy);
    gas_ = Gas();
    if (!gas_ready_) return;
    const auto& dim = spectrum->dim;
    gas_.n_tmp = dim.nd_tmp;
    gas_.n_pre = dim.nd_pre;
    gas_.n_frac = dim.nd_gas_frac;
    gas_.n_k = dim.nd_k_term;
    gas_.n_table = long(dim.nd_tmp) * dim.nd_pre * dim.nd_k_term;
    gas_.n_table_sb = gas_.n_table * dim.nd_gas_frac;
    auto [it, is_new] = tables_.try_emplace(spectrum);
    it->second.update(*spectrum);
    gas_.table = it->second.table;
    gas_.table_sb = it->second.table_sb;
    gas_.fac00 = fac00.d;
    gas_.fac01 = fac01.d;
    gas_.fac10 = fac10.d;
    gas_.fac11 = fac11.d;
    gas_.fgf = fgf.d;
    gas_.mix_ratio = mix_ratio.d;
    gas_.jp = dev_int(at_jp);
    gas_.jt = dev_int(at_jt);
    gas_.jtt = dev_int(at_jtt);
    gas_.jgf = dev_int(at_jgf);
    gas_.jgfp1 = dev_int(at_jgfp1);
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
      t.summed = false;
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
      std::string host_sum = sums_on_host() ? "LFRIC_RAD_DEVICE_SUMS" : check_sums(r);
      if (host_sum.empty() && r.control.l_tile) {
        if (n_tile_ < 0) n_tile_ = r.bound.n_tile;
        else if (n_tile_ != r.bound.n_tile) host_sum = "n_tile differs between segments";
      }
      t.summed = host_sum.empty();
      ++tm.count.on_device;
      if (t.summed) ++tm.count.summed;
      if (r.gases_on_device()) ++tm.count.gases;
      if (!t.summed && !sums_on_host() && env_on("LFRIC_RAD_DEVICE_REQUIRE"))
        throw std::runtime_error("rad_device: the sums of band " + std::to_string(i_band) + " need the host code (" + host_sum +
                                 ") and LFRIC_RAD_DEVICE_REQUIRE is set");
      any_clear_out_ = any_clear_out_ || r.l_clear_band;
    }
    for (std::size_t q = 0; q < tasks.size(); ++q)
      if (!why[q].empty()) ++tm.count.on_host;
    for (std::size_t q = 0; q < tasks.size(); ++q)
      if (!why[q].empty() && env_on("LFRIC_RAD_DEVICE_REQUIRE"))
        throw std::runtime_error("rad_device: band " + std::to_string(i_band) + " needs the host code (" + why[q] + ") and LFRIC_RAD_DEVICE_REQUIRE is set");
    if (have) {
      if (terms.first_sub.empty()) {  // no cloudy segment in this band
        terms.first_sub.assign(terms.scatter.size() + 1, 0);
        terms.sub_inv.assign(terms.scatter.size(), 1.0);
      }
      kernels(tasks, terms, i_band, tm, clock);
    }
    clock.reset();
    host_for("rad_device_host_solve", int(tasks.size()), [&](const int q) {
      RadianceCalcDev& r = *tasks[std::size_t(q)].rc;
      if (!r.pending || r.staged) return;
      if (r.gas_wanted) {  // band_setup has left gases out: again, with all of them (it sets everything it computes anew)
        r.gas_wanted = false;
        r.band_setup(i_band);
        r.gas_wanted = true;
      }
      r.solve_host();
    });
    tm.finish += clock.seconds();
  }

 private:
  const int* put(Buffer<int, Exec>& tab, const std::vector<int>& v) {
    const std::size_t at = tab.take(v.size());
    std::copy(v.begin(), v.end(), tab.host(at));
    return tab.dev(at);
  }

  void kernels(std::vector<Task>& tasks, const Terms& terms, const int i_band, Timing& tm, Kokkos::Timer& clock) {
    using namespace rad_pcf;
    Band b = base_;
    const long nc = nc_, nl = common_.n_layer;
    const bool solar = b.solar, cloud = b.n_type > 0;
    const long n_term = long(terms.scatter.size()), n_minor = long(terms.minor.size()), n_mt = long(terms.minor_weight.size());
    const long n_sub = cloud ? long(terms.sub_term.size()) : 0, n_comp = cloud ? common_.n_comp : 0;
    const long n_level = 2 * nl + 2;
    const bool mix = cloud && b.mode != cloud_mcica;
    const long n_mix_type = mix ? b.n_type : 0;
    b.n_term = int(n_term);
    b.n_minor = int(n_minor);
    b.n_minor_term = int(n_mt);
    b.n_sub = int(n_sub);

    itab_.start(terms.scatter.size() + terms.first_sub.size() + 2 * terms.sub_term.size() + terms.minor_first.size() + terms.minor_grey.size() +
                common_.type_comp.size() + 4 * terms.gas_k.size() + 1);
    b.term_scatter = put(itab_, terms.scatter);
    b.term_first_sub = put(itab_, terms.first_sub);
    b.sub_term = put(itab_, terms.sub_term);
    b.sub_index = put(itab_, terms.sub_index);
    b.minor_first = put(itab_, terms.minor_first);
    b.minor_grey = put(itab_, terms.minor_grey);
    b.type_comp = put(itab_, common_.type_comp);

    Gas g = gas_;
    g.term_species = put(itab_, terms.gas_species);
    g.term_k = put(itab_, terms.gas_k);
    g.term_sb = put(itab_, terms.gas_sb);
    g.term_host = put(itab_, terms.gas_host);
    if (gas_ready_) {  // the tables of this band (lower bounds are 1)
      g.table = gas_.table + gas_.n_table * spectrum_->dim.nd_species * (i_band - 1);
      g.table_sb = gas_.table_sb + gas_.n_table_sb * spectrum_->dim.nd_species_sb * (i_band - 1);
    }

    Pair sub_inv, minor_weight, k_host, k_grey_tot, k_ext_scat, asym, forward, asym_no_cloud, forward_no_cloud, ext_cmp, scat_cmp,
        asym_cmp, forward_cmp, t_grey_tot, t_ext_scat, t_asym, t_forward, diff_planck, diff_planck_2, inc_down, d_planck_surf, alb_diff, alb_dir;
    const long ir = solar ? 0 : 1, sw = solar ? 1 : 0, cl = cloud && !mix ? 1 : 0;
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
      t_grey_tot = a.get(nc, nl, n_mix_type);
      t_ext_scat = a.get(nc, nl, n_mix_type);
      t_asym = a.get(nc, nl, n_mix_type);
      t_forward = a.get(nc, nl, n_mix_type);
      k_host = a.get(nc, nl, terms.n_gas_host);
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
        for (const D& x : {t_grey_tot.h, t_ext_scat.h, t_asym.h, t_forward.h}) zero(x, n_mix_type);
        zero(k_host.h, terms.n_gas_host);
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
      if (t.cloudy && mix) {
        for (int k = 1; k <= n_mix_type; ++k)
          for (int i = r.n_cloud_top; i <= nl; ++i)
            for (int l = 1; l <= t.n; ++l) {
              t_grey_tot.h(c0 + l, i - 1, k - 1) = ss.k_grey_tot(l, i, k);
              t_ext_scat.h(c0 + l, i - 1, k - 1) = ss.k_ext_scat(l, i, k);
              t_asym.h(c0 + l, i - 1, k - 1) = ss.phase_fnc(l, i, 1, k);
              t_forward.h(c0 + l, i - 1, k - 1) = ss.forward_scatter(l, i, k);
            }
      } else if (t.cloudy) {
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
      for (std::size_t m = 0; m < terms.gas_k.size(); ++m) {
        if (terms.gas_host[m] < 0) continue;
        for (int i = 1; i <= nl; ++i)
          for (int l = 1; l <= t.n; ++l) k_host.h(c0 + l, i - 1, terms.gas_host[m]) = r.k_abs_layer(l, i, terms.gas_k[m] + 1, terms.gas_index[m]);
      }
    });
    tm.stage += clock.seconds();
    clock.reset();

    b.term_sub_inv = sub_inv.d.p;
    b.minor_weight = minor_weight.d.p;
    g.k_host = k_host.d;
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
    b.t_grey_tot = t_grey_tot.d;
    b.t_ext_scat = t_ext_scat.d;
    b.t_asym = t_asym.d;
    b.t_forward = t_forward.d;
    b.diff_planck = diff_planck.d;
    b.diff_planck_2 = diff_planck_2.d;
    b.inc_down = inc_down.d;
    b.d_planck_surf = d_planck_surf.d;
    b.alb_diff = alb_diff.d;
    b.alb_dir = alb_dir.d;

    const long n_solve = std::max(n_term, n_sub);
    const long n_mix = mix ? n_term : 0;
    carve(work_, [&](auto& a) {
      g.k = a.get(nc, nl, n_term + n_mt).d;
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
      b.w_s_up = a.get(nc, nl, solar || mix ? n_solve : 0).d;
      b.w_s_down = a.get(nc, nl, solar || mix ? n_solve : 0).d;
      b.x_beta = a.get(nc, nl, n_mix).d;
      b.x_gamma = a.get(nc, nl, n_mix).d;
      b.x_h = a.get(nc, nl, n_mix).d;
      b.x_s_up = a.get(nc, nl, n_mix).d;
      b.x_s_down = a.get(nc, nl, n_mix).d;
      b.sub_total = a.get(nc, n_level, n_sub).d;
      b.sub_direct = a.get(nc, nl + 1, sw * n_sub).d;
    });
    // The k-terms' fluxes: copied back only for the segments whose sums the host makes (the clear-sky ones last: they are not
    // always needed).
    bool host_sums = false, device_sums = false;
    for (const Task& t : tasks) {
      host_sums = host_sums || (t.rc->staged && !t.summed);
      device_sums = device_sums || t.summed;
    }
    Pair total, direct, total_clear, direct_clear;
    const std::size_t n_all_sky = std::size_t(nc * (n_level + sw * (nl + 1)) * n_term);
    carve(out_, [&](auto& a) {
      total = a.get(nc, n_level, n_term);
      direct = a.get(nc, nl + 1, sw * n_term);
      total_clear = a.get(nc, n_level, n_term);
      direct_clear = a.get(nc, nl + 1, sw * n_term);
    }, host_sums);
    b.total = total.d;
    b.direct = direct.d;
    b.total_clear = total_clear.d;
    b.direct_clear = direct_clear.d;

    b.k_major = g.k;
    b.k_minor = g.k;
    b.k_minor.p += nc * nl * n_term;
    in_.upload();
    itab_.upload();
    launch<Exec>("rad_gas_layer", GasLayer{b, g}, nc * nl * (n_term + n_mt));
    launch<Exec>("rad_minor_layer", MinorLayer{b}, nc * nl * n_mt);
    launch<Exec>("rad_minor_column", MinorColumn{b}, nc * n_minor);
    launch<Exec>("rad_grey_layer", GreyLayer{b}, nc * nl);
    launch<Exec>("rad_clear_layer", ClearLayer{b}, nc * nl * n_term);
    launch<Exec>("rad_clear_solve", ClearSolve{b}, nc * n_term);
    if (mix) {
      launch<Exec>("rad_mix_layer", MixLayer{b}, nc * nl * n_sub);
      launch<Exec>("rad_mix_solve", MixSolve{b}, nc * n_sub);
    } else {
      launch<Exec>("rad_cloud_layer", CloudLayer{b}, nc * nl * n_sub);
      launch<Exec>("rad_cloud_solve", CloudSolve{b}, nc * n_sub);
    }
    launch<Exec>("rad_combine", Combine{b}, nc * n_level * n_term);
    fence_checked();
    tm.kernels += clock.seconds();
    if (device_sums) sum_terms(tasks, terms, b, tm);
    clock.reset();
    if (host_sums) out_.download(any_clear_out_ ? 2 * n_all_sky : n_all_sky);
    fence_checked();
    tm.copy += clock.seconds();

    for (Task& t : tasks) {
      if (!t.rc->staged) continue;
      t.rc->summed = t.summed;
      if (t.summed) continue;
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

  // Adds the band's k-terms to the running totals of the segments (radout), which stay on the host: they go to the device and
  // come back once per band, instead of the fluxes of every k-term.
  void sum_terms(std::vector<Task>& tasks, const Terms& terms, const Band& b, Timing& tm) {
    Kokkos::Timer clock;
    const long nc = nc_;
    const int nl = b.nl, n_term = b.n_term;
    std::vector<const SumField*> fields;
    std::vector<int> row0, n_level, row_field, row_level, kind, clear, first, weight;
    for (const SumField& f : sum_fields()) {
      bool any = false;
      for (const Task& t : tasks) any = any || (t.summed && wants(f, *t.rc));
      if (!any) continue;
      const bool tile = f.kind == sum_tile_lw || f.kind == sum_tile_sw;
      const int n = f.surface ? 1 : tile ? n_tile_ : f.kind == sum_div ? nl : nl + 1;
      row0.push_back(int(row_field.size()));
      n_level.push_back(n);
      for (int i = 0; i < n; ++i) {
        row_field.push_back(int(fields.size()));
        row_level.push_back(f.surface ? nl : i);
      }
      fields.push_back(&f);
      kind.push_back(f.kind);
      clear.push_back(f.clear);
      first.push_back(terms.first[f.first]);
      weight.push_back(f.weight);
    }
    const long n_row = long(row_field.size()), n_tile = std::max(n_tile_, 0);
    Sums s;
    s.n_row = int(n_row);
    stab_.start(2 * row_field.size() + 4 * fields.size());
    s.row_field = put(stab_, row_field);
    s.row_level = put(stab_, row_level);
    s.kind = put(stab_, kind);
    s.clear = put(stab_, clear);
    s.first = put(stab_, first);
    s.weight = put(stab_, weight);
    Pair value, w, tile_diff, tile_dir, tile_planck, air_planck;
    const long ir = b.solar ? 0 : 1;
    carve(sums_, [&](auto& a) {
      value = a.get(nc, n_row, 1);  // (first: the part that is copied back)
      w = a.get(n_term, n_sum_weight, 1);
      tile_diff = a.get(nc, n_tile, 1);
      tile_dir = a.get(nc, n_tile, 1 - ir);
      tile_planck = a.get(nc, n_tile, ir);
      air_planck = a.get(nc, 1, ir);
    });
    std::copy(terms.sum_weight.begin(), terms.sum_weight.end(), w.h.p);
    host_for("rad_device_stage_sums", int(tasks.size()), [&](const int q) {
      const Task& t = tasks[std::size_t(q)];
      const RadianceCalcDev& r = *t.rc;
      const int c0 = t.col0 - 1;
      for (std::size_t f = 0; f < fields.size(); ++f) {
        const bool mine = t.summed && wants(*fields[f], r);
        for (int i = 0; i < n_level[f]; ++i) {
          if (!mine || first[f]) {
            for (int l = 1; l <= t.n; ++l) value.h(c0 + l, row0[f] + i) = 0.0;  // (not read, or not this segment's)
          } else {
            const FieldRef x(*fields[f], r);
            for (int l = 1; l <= t.n; ++l) value.h(c0 + l, row0[f] + i) = x(l, i);
          }
        }
      }
      const bool tiles = t.summed && r.control.l_tile;
      for (int k = 0; k < n_tile; ++k)
        for (int l = 1; l <= t.n; ++l) {
          tile_diff.h(c0 + l, k) = tiles ? r.bound.rho_alb_tile(l, rad_pcf::ip_surf_alb_diff, k + 1, r.i_band) : 0.0;
          if (ir) tile_planck.h(c0 + l, k) = tiles ? r.planck.flux_tile(l, k + 1) : 0.0;
          else tile_dir.h(c0 + l, k) = tiles ? r.bound.rho_alb_tile(l, rad_pcf::ip_surf_alb_dir, k + 1, r.i_band) : 0.0;
        }
      if (ir)
        for (int l = 1; l <= t.n; ++l) air_planck.h(c0 + l) = t.summed ? r.planck.flux(l, nl) : 0.0;
    });
    s.w = w.d.p;
    s.value = value.d;
    s.tile_diff = tile_diff.d;
    s.tile_dir = tile_dir.d;
    s.tile_planck = tile_planck.d;
    s.air_planck = air_planck.d;
    tm.sums += clock.seconds();
    clock.reset();
    sums_.upload();
    stab_.upload();
    launch<Exec>("rad_sum_fields", SumFields{b, s}, nc * n_row);
    fence_checked();
    tm.kernels += clock.seconds();
    clock.reset();
    sums_.download(std::size_t(nc * n_row));
    fence_checked();
    tm.copy += clock.seconds();
    clock.reset();
    host_for("rad_device_store_sums", int(tasks.size()), [&](const int q) {
      const Task& t = tasks[std::size_t(q)];
      if (!t.summed) return;
      RadianceCalcDev& r = *t.rc;
      const int c0 = t.col0 - 1;
      for (std::size_t f = 0; f < fields.size(); ++f) {
        if (!wants(*fields[f], r)) continue;
        const FieldRef x(*fields[f], r);
        for (int i = 0; i < n_level[f]; ++i)
          for (int l = 1; l <= t.n; ++l) x(l, i) = value.h(c0 + l, row0[f] + i);
      }
      // without l_clear, the first k-term sets the clear-sky sums to zero
      if (!r.l_clear_band)
        for (const SumField& f : sum_fields()) {
          if (!f.clear || !f.has(r.control) || !terms.first[f.first]) continue;
          const FieldRef x(f, r);
          for (int i = 0; i < (f.kind == sum_div ? nl : nl + 1); ++i)
            for (int l = 1; l <= t.n; ++l) x(l, i) = 0.0;
        }
      const int channel = r.control.map_channel(r.i_band);
      r.l_initial_channel(channel) = false;
      r.l_initial = false;
      r.l_initial_band(r.i_band) = false;
      if (r.control.l_tile) r.l_initial_channel_tile(channel) = false;
    });
    tm.sums += clock.seconds();
  }
};

template <class Exec>
Engine<Exec>& engine() {
  static auto* e = new Engine<Exec>;  // never freed: its views would outlive Kokkos
  return *e;
}

// The bands, for tasks that have begun.
template <class Exec>
void run_bands(std::vector<Task>& tasks, Timing& tm) {
  const int n_task = int(tasks.size());
  if (n_task == 0) return;
  Kokkos::Timer clock;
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
  tm.setup += clock.seconds();
  run_bands<Exec>(tasks, tm);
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
  // McICA (gal10, aqua), or a clear and a cloudy region in each layer (ral4 and the lw_inc, sw_inc kernels)
  const bool ok = i_cloud_representation == ip_cloud_off || i_cloud_representation == ip_cloud_ice_water ||
                  i_cloud_representation == ip_cloud_combine_ice_water ||
                  (i_inhom != ip_mcica &&
                   (i_cloud_representation == ip_cloud_homogen || i_cloud_representation == ip_cloud_combine_homogen));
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

RunCounts run_tasks(const std::vector<RadianceCalcDev*>& calcs, const bool kernels_on_host) {
  std::vector<Task> tasks(calcs.size());
  for (std::size_t q = 0; q < calcs.size(); ++q) {
    tasks[q].rc = calcs[q];
    calcs[q]->begin();
  }
  Timing tm;
  if (kernels_on_host) run_bands<HostExec>(tasks, tm);
  else run_bands<DevExec>(tasks, tm);
  for (RadianceCalcDev* rc : calcs) rc->end();
  return tm.count;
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
    std::fprintf(stderr, "rad_device: %d columns, %zu segments: set-up %.4f s, staging %.4f s, copy in and kernels %.4f s, copy out %.4f s, sums to and from radout %.4f s, the rest of the host's sums and diagnostics %.4f s\n",
                 n_columns, segments.size(), tm.setup, tm.stage, tm.kernels, tm.copy, tm.sums, tm.finish);
}

}  // namespace lfric::physics::rad_dev
