// Lower-overhead support for the boundary-layer and surface device kernels (CUDA builds): mirrors that avoid needless
// transfers, module constants uploaded only when they changed, and one device-memory arena shared by the kernels.
// Everything here is active only with LFRIC_BL2_DEVICE=1 (devphys::bl2_enabled()); without it MirrorSet and
// launch_columns do what device_physics.hpp's Mirror and the kernels' own launch loops did.
//
// Why a launch was expensive (read from the code, not measured):
//   * arrays the record holds by value (the dofmaps and the integer fields) went through devphys::scratch slots, which are
//     managed memory shared by all kernels: every call wrote them on the host (their pages went back to the host) and the
//     kernel then faulted them in again, although the dofmaps never change;
//   * arrays held by reference were sent to the device before and back to the host after every launch, inputs included;
//   * every module constant was uploaded on every call (over a hundred copies for bl_exp);
//   * the arena was managed memory in a slot that another kernel uses for a mirror, and the 192 MB limit cut a C12 mesh of
//     864 columns into two launches (one of them of a few columns, which takes as long as the full one).
//
// CORRECTNESS: when a device copy may be reused. There are three kinds of data, with one rule each.
//   1. Record arrays held by value (bytes). A device buffer is kept per argument name, with a host shadow: the exact bytes
//      the device buffer holds. A call compares ALL the bytes of the host array with the shadow (memcmp) and uploads
//      unless they are equal and the entry is valid. Nothing has to tell the cache that the host changed something: the
//      host values are the authority on every call. The one thing memcmp cannot see is a write by the DEVICE, so an entry
//      a kernel can write (its functor's member is a pointer to non-const) is marked invalid before the launch and becomes
//      valid again only when finish() has copied the results back and made them the shadow. If the launch fails or
//      finish() is not reached, the entry stays invalid.
//   2. Record arrays held by reference (ext) are managed memory: there is a single coherent array and the CUDA driver keeps
//      it so. Nothing is cached, so nothing can be stale; prefetches and the read-mostly advice only change where the
//      pages are when they are next touched.
//   3. Module constants (UploadShadow): the same rule as 1, and the device cannot write __constant__ memory. This takes the
//      program to stay loaded on the device from the first launch to the last: nothing in the port calls cudaDeviceReset,
//      which would lose the values without a trace here.
#pragma once

#include "support/device_physics.hpp"

#include <cstdlib>
#include <cstring>

namespace lfric::physics::devphys {

// The opt-in switch of the kernels and the caching that have not been tested yet: LFRIC_BL2_DEVICE=1 (CUDA builds, and
// not with LFRIC_PHYS_DEVICE=0).
inline bool bl2_enabled() {
  static const bool on = [] {
    const char* e = std::getenv("LFRIC_BL2_DEVICE");
    return e && std::strcmp(e, "1") == 0 && enabled();
  }();
  return on;
}

// Registers a kernel as a device kernel (its fields come by reference) only when the switch is on, so that without it the
// host path gets the record it always got.
struct Bl2DeviceRegistrar {
  explicit Bl2DeviceRegistrar(const char* kernel) {
    if (bl2_enabled()) kcap::device_kernels().insert(kernel);
  }
};

}  // namespace lfric::physics::devphys

#ifdef KOKKOS_ENABLE_CUDA

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <deque>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "support/dev_arena.hpp"

namespace lfric::physics::devphys {

inline void cuda_require(const cudaError_t e, const char* what) {
  if (e != cudaSuccess) throw std::runtime_error(std::string("devphys: ") + what + ": " + cudaGetErrorString(e));
}

// The last bytes uploaded to one __constant__ variable. changed() compares the host's value with them and records it.
struct UploadShadow {
  std::vector<unsigned char> bytes;
  bool changed(const void* host, const std::size_t n) {
    if (bytes.size() == n && std::memcmp(bytes.data(), host, n) == 0) return false;
    const auto* p = static_cast<const unsigned char*>(host);
    bytes.assign(p, p + n);
    return true;
  }
  // Takes the result of the upload: after a failed one nothing is known of the device's value.
  void sent(const cudaError_t e) {
    if (e == cudaSuccess) return;
    bytes.clear();
    cuda_require(e, "upload of a module variable");
  }
};

namespace detail {

struct CachedBuffer {
  void* dev = nullptr;  // device memory (cudaMalloc)
  std::size_t cap = 0;
  std::vector<unsigned char> shadow;  // the bytes `dev` holds, when valid
  bool valid = false;
};

inline std::map<std::string, CachedBuffer>& mirror_cache() {
  static auto* c = new std::map<std::string, CachedBuffer>;  // never freed, as device_physics.cpp's slots
  return *c;
}

// Makes b.dev hold the n bytes at `host` (rule 1 above).
inline void upload_if_changed(CachedBuffer& b, const void* host, const std::size_t n) {
  if (n > b.cap) {
    b.valid = false;
    if (b.dev) cuda_require(cudaFree(b.dev), "free a mirror");
    b.dev = nullptr;
    b.cap = 0;
    cuda_require(cudaMalloc(&b.dev, n), "allocate a mirror");
    b.cap = n;
  }
  if (b.valid && b.shadow.size() == n && std::memcmp(b.shadow.data(), host, n) == 0) return;
  b.valid = false;
  const auto* p = static_cast<const unsigned char*>(host);
  b.shadow.assign(p, p + n);
  cuda_require(cudaMemcpyAsync(b.dev, b.shadow.data(), n, cudaMemcpyHostToDevice, Kokkos::DefaultExecutionSpace().cuda_stream()),
               "copy to the device");
  b.valid = true;
}

inline bool read_mostly(void* p, const std::size_t bytes) {
  int v = 0;
  if (cudaMemRangeGetAttribute(&v, sizeof(v), cudaMemRangeAttributeReadMostly, p, bytes) != cudaSuccess) {
    cudaGetLastError();  // only a hint: wait() must not report it as a failed launch
    return false;
  }
  return v == 1;
}

inline void advise(void* p, const std::size_t bytes, const bool read_mostly_on) {
  cudaMemLocation loc;
  loc.type = cudaMemLocationTypeDevice;
  loc.id = 0;
  if (cudaMemAdvise(p, bytes, read_mostly_on ? cudaMemAdviseSetReadMostly : cudaMemAdviseUnsetReadMostly, loc) != cudaSuccess)
    cudaGetLastError();
}

}  // namespace detail

// The record arrays of one launch. m("name_data") gives a reference that converts to the pointer type of the functor
// member it is assigned to; that type says what the kernel does with the array: a pointer to const is an input, a pointer
// to non-const may be written (the compiler holds the kernel to it).
//
//   MirrorSet m(r, devphys::bl2_enabled());
//   f.theta = m("theta_data");  // const double* theta: input
//   f.tau = m("tau_data");      // double* tau: input and output
//   launch_columns(f, ...);
//   m.finish();
class MirrorSet {
 public:
  MirrorSet(kcap::Record& r, const bool cached) : r_(r), cached_(cached) {}
  MirrorSet(const MirrorSet&) = delete;
  MirrorSet& operator=(const MirrorSet&) = delete;

  class Ref {
   public:
    template <class T>
    operator T*() const {
      using V = std::remove_const_t<T>;
      static_assert(std::is_same_v<V, double> || std::is_same_v<V, int32_t>, "MirrorSet: double and int32_t arrays only");
      return static_cast<T*>(set_->acquire(name_, std::is_same_v<V, double> ? kcap::R8 : kcap::I4,
                                               !std::is_const_v<T> && !input_, std::is_const_v<T>));
    }

   private:
    friend class MirrorSet;
    Ref(MirrorSet* set, std::string name, const bool input) : set_(set), name_(std::move(name)), input_(input) {}
    MirrorSet* set_;
    std::string name_;
    bool input_;
  };

  Ref operator()(const std::string& name) { return Ref(this, name, false); }

  // An array that the kernel only reads although its functor's member is a pointer to non-const (bl_exp_code declares its
  // inputs so). It is not copied back. As the compiler does not vouch for it, the mirror of a value-held one is not reused.
  Ref input(const std::string& name) { return Ref(this, name, true); }

  // The device copy of input values that are not in the record (a runner's own table). `key` names the table.
  static const double* table(const std::string& key, const std::vector<double>& v) {
    if (v.empty()) return nullptr;
    detail::CachedBuffer& b = detail::mirror_cache()["table: " + key];
    detail::upload_if_changed(b, v.data(), v.size() * sizeof(double));
    return static_cast<const double*>(b.dev);
  }

  // A written array that the next reader takes on the device: finish() does not send it back to the host (where it lives
  // is only a question of speed: managed memory). Ignored without caching.
  void stay(const std::string& name) { stay_.insert(name); }

  // The first scratch slot that no mirror of this set uses.
  int next_slot() const { return slot_; }

  // Waits for the launch, copies the results back to the record and (rule 1 above) makes them the shadows.
  void finish() {
    wait();
    if (!cached_) {
      for (const Item& it : items_)
        if (it.written) it.plain.out();
      for (const Item& it : items_)
        if (!it.written) it.plain.done();
      return;
    }
    for (const Item& it : items_) {
      if (!it.written) continue;
      if (it.in_place) {
        if (stay_.count(it.name) == 0 && !fields_stay()) prefetch(it.array->ext, it.array->ext_bytes, false);
        continue;
      }
      if (!it.cache) continue;  // an empty array
      std::vector<unsigned char>& bytes = it.array->bytes;
      cuda_require(cudaMemcpy(bytes.data(), it.cache->dev, bytes.size(), cudaMemcpyDeviceToHost), "copy to the host");
      it.cache->shadow = bytes;
      it.cache->valid = true;
    }
  }

 private:
  struct Item {
    std::string name;
    kcap::Array* array = nullptr;
    detail::CachedBuffer* cache = nullptr;
    Mirror plain;
    bool in_place = false, written = false;
  };

  void* acquire(const std::string& name, const kcap::Type type, const bool written, const bool is_const) {
    for (const Item& it : items_)
      if (it.name == name) throw std::logic_error("MirrorSet: " + name + " is mirrored twice");
    kcap::Array& a = r_.get(name);
    if (a.type != type) throw std::runtime_error("MirrorSet: argument " + name + " has another type");
    Item it;
    it.name = name;
    it.array = &a;
    it.written = written;
    void* p = nullptr;
    if (!cached_) {
      it.plain = mirror(r_, name, slot_++);
      p = it.plain.dev;
    } else if (a.ext && a.ext_bytes > 0) {
      it.in_place = true;
      p = a.ext;
      if (fields_stay()) {  // (LFRIC_RESIDENT: the store has sent it, and says where it stays)
        items_.push_back(it);
        return p;
      }
      // An input is read by several kernels, on both sides, between two writes. With the read-mostly advice a prefetch
      // copies the pages instead of moving them, so the host keeps its own and nothing has to come back; a write on
      // either side drops the copies (the driver does this). An array written here must not have the advice, which would
      // make every first write of a page fault. The attribute is asked for each time because freeing an array loses it.
      const bool rm = detail::read_mostly(p, a.ext_bytes);
      if (rm == written) detail::advise(p, a.ext_bytes, !written);
      prefetch(p, a.ext_bytes, true);
    } else if (!a.bytes.empty()) {
      detail::CachedBuffer& b = detail::mirror_cache()[name];
      detail::upload_if_changed(b, a.bytes.data(), a.bytes.size());
      if (!is_const) b.valid = false;  // the kernel may write it: until finish() has copied it back, if it does
      it.cache = &b;
      p = b.dev;
    }
    // (an empty array, a diagnostic that is not sampled: a null pointer, which the kernel never follows)
    items_.push_back(it);
    return p;
  }

  kcap::Record& r_;
  bool cached_;
  int slot_ = 0;
  std::deque<Item> items_;
  std::set<std::string> stay_;
};

// The arena of launch_columns with caching: device memory, grow-only, shared by the kernels (they run one at a time and
// every launch starts from an empty arena, so its contents never carry over).
inline void* device_arena(const std::size_t bytes) {
  static void* p = nullptr;
  static std::size_t cap = 0;
  if (bytes > cap) {
    if (p) cuda_require(cudaFree(p), "free the arena");
    p = nullptr;
    cap = 0;
    cuda_require(cudaMalloc(&p, bytes), "allocate the arena");
    cap = bytes;
  }
  return p;
}

// Runs f (with f.first set to the first column of each launch) for columns 0..ncol-1, one thread per column, each with
// `slice` bytes of arena. The columns run in chunks so that the arena stays a modest buffer; `slot` is a free scratch slot
// (used without caching only). LFRIC_BDEV_PEAK=1 prints the highest arena use of any column. Waits for the kernel.
template <class F>
void launch_columns(F f, const int ncol, const std::size_t slice, const bool cached, const int slot, const char* label) {
  if (ncol < 1) return;
  const auto t_launch = std::chrono::steady_clock::now();
  int chunk;
  void* arena;
  if (cached) {
    const int most = int(std::max<std::size_t>(64, std::min<std::size_t>(16384, (std::size_t(512) << 20) / slice)));
    const int launches = (ncol + most - 1) / most;  // equal chunks: a short last one would cost as much as a full one
    chunk = (ncol + launches - 1) / launches;
    arena = device_arena(std::size_t(chunk) * slice);
  } else {
    chunk = int(std::max<std::size_t>(64, std::min<std::size_t>(4096, (std::size_t(192) << 20) / slice)));
    arena = scratch(slot, std::size_t(std::min(chunk, ncol)) * slice);
  }
  for (int first = 0; first < ncol; first += chunk) {
    f.first = first;
    devarena::column_launch(f, std::min(chunk, ncol - first), arena, slice);
  }
  wait();
  if (std::getenv("LFRIC_BDEV_PEAK")) {
    // (the first launch's columns: a shorter last launch leaves the headers of the others as they were)
    const int n = std::min(chunk, ncol);
    std::vector<std::size_t> head(std::size_t(n) * 4);  // the slices' headers {top, last block, peak, pad}
    if (cached) {
      cuda_require(cudaMemcpy2D(head.data(), 32, arena, slice, 32, std::size_t(n), cudaMemcpyDeviceToHost), "read the arena's headers");
    } else {
      for (int c = 0; c < n; ++c) std::memcpy(&head[std::size_t(c) * 4], static_cast<const char*>(arena) + std::size_t(c) * slice, 32);
    }
    std::size_t peak = 0;
    for (int c = 0; c < n; ++c) peak = std::max(peak, head[std::size_t(c) * 4 + 2]);
    std::fprintf(stderr, "%s device: arena peak %zu of %zu bytes, %d columns, launch+kernel %.3f s\n", label, peak, slice, ncol,
                 std::chrono::duration<double>(std::chrono::steady_clock::now() - t_launch).count());
  }
}

// Whether the index ranges [start, start + length) are pairwise disjoint. A kernel whose cells write dofs of shared spaces
// may run its cells at the same time, with the results of the serial loop, exactly when no two of them write (or one writes
// and another reads) the same element. The answer for the last ranges of each `memo` is kept with the ranges themselves
// and reused only when they are all equal.
struct DisjointMemo {
  std::vector<std::int64_t> key;
  bool answer = false;
};
inline bool ranges_disjoint(const std::vector<std::int64_t>& start_length_pairs, DisjointMemo& memo) {
  if (!memo.key.empty() && memo.key == start_length_pairs) return memo.answer;
  std::vector<std::array<std::int64_t, 2>> v(start_length_pairs.size() / 2);
  for (std::size_t i = 0; i < v.size(); ++i) v[i] = {start_length_pairs[2 * i], start_length_pairs[2 * i + 1]};
  std::sort(v.begin(), v.end());
  bool ok = true;
  for (std::size_t i = 1; i < v.size() && ok; ++i) ok = v[i - 1][0] + v[i - 1][1] <= v[i][0];
  memo.key = start_length_pairs;
  memo.answer = ok;
  return ok;
}

}  // namespace lfric::physics::devphys

#endif  // KOKKOS_ENABLE_CUDA
