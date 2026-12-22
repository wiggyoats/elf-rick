// farray_dev.hpp's arrays (V1..V3 views, A1..A3 owning arrays: the same bounds, methods and signalling-NaN fill) over storage that
// is interleaved between the threads of a warp (dev_column.hpp), CUDA builds only. An opt-in for the generated copy of bl_exp and
// bl_imp: tools/gen_bl_device.py --interleaved, or -DLFRIC_BDEV_INTERLEAVED.
//
// Element i of an array of several elements lies one row (stride_of<T> elements) after element i - 1, and the 32 threads of a warp
// have theirs side by side, so a warp in step reads one 256-byte row where farray_dev.hpp's contiguous slices touch 32 separate cache lines.
// An array of one element (all those over the points: a thread has one column) is kept in the object, so in the thread's
// registers or stack, without the arena's bookkeeping.
//
// p, data() and &a(i, k) stay plain pointers to an element. So a pointer may be used to build a view, or be given to a routine that
// reads one element (the qsat routines with one point), but not be indexed as a contiguous array: the generator
// stops when the boundary layer's code does anything else with one. That is also why the code of the other
// kernels (bm_ctl, ls_cld, the JULES albedos), which index raw pointers, keeps farray_dev.hpp.
//
// An element narrower than 8 bytes still has a word of its own. Packed rows (32 ints in 128 bytes) would be right only while every
// thread of the warp has its arena counter at the same place: a thread's int would lie in another thread's word, and once
// their counters differ (a branch that allocates in some columns only) that word can belong to a live array of the other thread.
//
// Memory: arrays are locals and go back in reverse order; one that is not on top of the arena when it is destroyed (an array
// assigned from a temporary) stays until the column ends, which costs space but never frees memory in use. An arena that runs
// out traps the kernel.
#pragma once

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>

#include "support/dev_column.hpp"
#include "support/device_mirror_cache.hpp"

#ifdef KOKKOS_ENABLE_CUDA

namespace lfric::physics::bdev {
inline namespace col {  // (its own names: another translation unit has farray_dev.hpp's types)

// Elements of T from one element of an array to the next: a row of 32 words.
template <class T>
constexpr std::size_t stride_of = devarena::column_lanes * (8 / sizeof(T));

namespace detail {
// n elements, a word each; `start` and `words` say which part of the arena they are.
template <class T>
KOKKOS_INLINE_FUNCTION T* col_take(const std::size_t n, std::uint64_t& start, std::uint64_t& words) {
  static_assert(8 % sizeof(T) == 0, "farray_dev_col: an element must divide a word");
  words = n;
#ifdef __CUDA_ARCH__
  return reinterpret_cast<T*>(devarena::detail::col_alloc(words, start));
#else
  start = 0;
  Kokkos::abort("farray_dev_col: device code only");
  return nullptr;
#endif
}
KOKKOS_INLINE_FUNCTION void col_give(const std::uint64_t start, const std::uint64_t words) {
#ifdef __CUDA_ARCH__
  if (devarena::detail::col_origin()[0] == start + words) devarena::detail::col_release(start);
#else
  (void)start;
  (void)words;
#endif
}
}  // namespace detail

template <class T>
class dvec {
 public:
  KOKKOS_INLINE_FUNCTION dvec() {}
  KOKKOS_INLINE_FUNCTION explicit dvec(std::size_t n, T v = T()) { assign(n, v); }
  dvec(const dvec&) = delete;
  dvec& operator=(const dvec&) = delete;
  KOKKOS_INLINE_FUNCTION dvec(dvec&& o) { take(o); }
  KOKKOS_INLINE_FUNCTION dvec& operator=(dvec&& o) {
    if (this != &o) {
      free_();
      take(o);
    }
    return *this;
  }
  KOKKOS_INLINE_FUNCTION ~dvec() { free_(); }
  KOKKOS_INLINE_FUNCTION void assign(std::size_t n, T v) {
    free_();
    n_ = n;
    if (n == 1) {
      one_ = v;
    } else if (n > 1) {
      p_ = detail::col_take<T>(n, start_, words_);
      for (std::size_t i = 0; i < n; ++i) p_[i * stride_of<T>] = v;
    }
  }
  // The address of element 0; element i is at data() + i * stride_of<T>.
  KOKKOS_INLINE_FUNCTION T* data() { return n_ == 1 ? &one_ : p_; }
  KOKKOS_INLINE_FUNCTION const T* data() const { return n_ == 1 ? &one_ : p_; }
  KOKKOS_INLINE_FUNCTION T& operator[](std::size_t i) { return data()[i * stride_of<T>]; }
  KOKKOS_INLINE_FUNCTION const T& operator[](std::size_t i) const { return data()[i * stride_of<T>]; }
  KOKKOS_INLINE_FUNCTION std::size_t size() const { return n_; }
  KOKKOS_INLINE_FUNCTION bool empty() const { return n_ == 0; }

 private:
  KOKKOS_INLINE_FUNCTION void take(dvec& o) {
    p_ = o.p_;
    one_ = o.one_;
    n_ = o.n_;
    start_ = o.start_;
    words_ = o.words_;
    o.p_ = nullptr;
    o.n_ = 0;
  }
  KOKKOS_INLINE_FUNCTION void free_() {
    if (p_) detail::col_give(start_, words_);
    p_ = nullptr;
    n_ = 0;
  }
  T* p_ = nullptr;
  T one_ = T();
  std::size_t n_ = 0;
  std::uint64_t start_ = 0, words_ = 0;
};

template <class T>
KOKKOS_INLINE_FUNCTION T uninit_value() {
  if constexpr (std::numeric_limits<T>::is_integer) return T(31173);
  else if constexpr (std::numeric_limits<T>::has_signaling_NaN) return std::numeric_limits<T>::signaling_NaN();
  else return T();
}

KOKKOS_INLINE_FUNCTION int fext(int lo, int hi) { return hi >= lo ? hi - lo + 1 : 0; }

template <class T>
struct V1 {
  T* p = nullptr;
  int lo = 1;
  int n = 0;
  KOKKOS_INLINE_FUNCTION T& operator()(int i) const { return p[std::size_t(i - lo) * stride_of<T>]; }
  KOKKOS_INLINE_FUNCTION int lb(int = 1) const { return lo; }
  KOKKOS_INLINE_FUNCTION int ub(int = 1) const { return lo + n - 1; }
  KOKKOS_INLINE_FUNCTION int size(int = 0) const { return n; }
  KOKKOS_INLINE_FUNCTION V1 view() const { return *this; }
};

template <class T>
struct V2 {
  T* p = nullptr;
  int lo1 = 1, n1 = 1, lo2 = 1;
  int n2 = 0;
  KOKKOS_INLINE_FUNCTION T& operator()(int i, int k) const { return p[std::size_t((i - lo1) + std::size_t(k - lo2) * n1) * stride_of<T>]; }
  KOKKOS_INLINE_FUNCTION int lb(int d = 1) const { return d == 1 ? lo1 : lo2; }
  KOKKOS_INLINE_FUNCTION int ub(int d = 1) const { return d == 1 ? lo1 + n1 - 1 : lo2 + n2 - 1; }
  KOKKOS_INLINE_FUNCTION int size(int d = 0) const { return d == 0 ? n1 * n2 : (d == 1 ? n1 : n2); }
  KOKKOS_INLINE_FUNCTION V2 view() const { return *this; }
};

template <class T>
struct V3 {
  T* p = nullptr;
  int lo1 = 1, n1 = 1, lo2 = 1, n2 = 1, lo3 = 1;
  int n3 = 0;
  KOKKOS_INLINE_FUNCTION T& operator()(int i, int j, int k) const {
    return p[std::size_t((i - lo1) + std::size_t(j - lo2) * n1 + std::size_t(k - lo3) * n1 * n2) * stride_of<T>];
  }
  KOKKOS_INLINE_FUNCTION int lb(int d = 1) const { return d == 1 ? lo1 : (d == 2 ? lo2 : lo3); }
  KOKKOS_INLINE_FUNCTION int ub(int d = 1) const {
    return d == 1 ? lo1 + n1 - 1 : (d == 2 ? lo2 + n2 - 1 : lo3 + n3 - 1);
  }
  KOKKOS_INLINE_FUNCTION int size(int d = 0) const {
    return d == 0 ? n1 * n2 * n3 : (d == 1 ? n1 : (d == 2 ? n2 : n3));
  }
  KOKKOS_INLINE_FUNCTION V3 view() const { return *this; }
};

template <class T>
struct A1 {
  dvec<T> v;
  int lo = 1;
  KOKKOS_INLINE_FUNCTION A1() {}
  KOKKOS_INLINE_FUNCTION A1(int lo_, int hi, T init = uninit_value<T>()) : v(fext(lo_, hi), init), lo(lo_) {
    alloc_flag = true;
  }
  KOKKOS_INLINE_FUNCTION T& operator()(int i) { return v[i - lo]; }
  KOKKOS_INLINE_FUNCTION const T& operator()(int i) const { return v[i - lo]; }
  KOKKOS_INLINE_FUNCTION operator V1<T>() { return {v.data(), lo, int(v.size())}; }
  KOKKOS_INLINE_FUNCTION V1<T> view() { return {v.data(), lo, int(v.size())}; }
  KOKKOS_INLINE_FUNCTION int lb(int = 1) const { return lo; }
  KOKKOS_INLINE_FUNCTION int ub(int = 1) const { return lo + int(v.size()) - 1; }
  KOKKOS_INLINE_FUNCTION int size(int = 0) const { return int(v.size()); }
  KOKKOS_INLINE_FUNCTION bool allocated() const { return !v.empty() || alloc_flag; }
  bool alloc_flag = false;
};

template <class T>
struct A2 {
  dvec<T> v;
  int lo1 = 1, n1 = 1, lo2 = 1;
  int n2z = 0;
  KOKKOS_INLINE_FUNCTION A2() {}
  KOKKOS_INLINE_FUNCTION A2(int lo1_, int hi1, int lo2_, int hi2, T init = uninit_value<T>())
      : v(std::size_t(fext(lo1_, hi1)) * fext(lo2_, hi2), init), lo1(lo1_), n1(fext(lo1_, hi1)), lo2(lo2_),
        n2z(fext(lo2_, hi2)) {
    alloc_flag = true;
  }
  KOKKOS_INLINE_FUNCTION T& operator()(int i, int k) { return v[(i - lo1) + std::size_t(k - lo2) * n1]; }
  KOKKOS_INLINE_FUNCTION operator V2<T>() { return {v.data(), lo1, n1, lo2, n2()}; }
  KOKKOS_INLINE_FUNCTION V2<T> view() { return {v.data(), lo1, n1, lo2, n2()}; }
  KOKKOS_INLINE_FUNCTION int n2() const { return n1 > 0 ? int(v.size()) / n1 : n2z; }
  KOKKOS_INLINE_FUNCTION int lb(int d = 1) const { return d == 1 ? lo1 : lo2; }
  KOKKOS_INLINE_FUNCTION int ub(int d = 1) const { return d == 1 ? lo1 + n1 - 1 : lo2 + n2() - 1; }
  KOKKOS_INLINE_FUNCTION int size(int d = 0) const { return d == 0 ? int(v.size()) : (d == 1 ? n1 : n2()); }
  KOKKOS_INLINE_FUNCTION bool allocated() const { return !v.empty() || alloc_flag; }
  bool alloc_flag = false;
};

template <class T>
struct A3 {
  dvec<T> v;
  int lo1 = 1, n1 = 1, lo2 = 1, n2 = 1, lo3 = 1;
  int n3z = 0;
  KOKKOS_INLINE_FUNCTION A3() {}
  KOKKOS_INLINE_FUNCTION A3(int lo1_, int hi1, int lo2_, int hi2, int lo3_, int hi3, T init = uninit_value<T>())
      : v(std::size_t(fext(lo1_, hi1)) * fext(lo2_, hi2) * fext(lo3_, hi3), init), lo1(lo1_), n1(fext(lo1_, hi1)),
        lo2(lo2_), n2(fext(lo2_, hi2)), lo3(lo3_), n3z(fext(lo3_, hi3)) {
    alloc_flag = true;
  }
  KOKKOS_INLINE_FUNCTION T& operator()(int i, int j, int k) {
    return v[(i - lo1) + std::size_t(j - lo2) * n1 + std::size_t(k - lo3) * n1 * n2];
  }
  KOKKOS_INLINE_FUNCTION operator V3<T>() { return {v.data(), lo1, n1, lo2, n2, lo3, n3()}; }
  KOKKOS_INLINE_FUNCTION V3<T> view() { return {v.data(), lo1, n1, lo2, n2, lo3, n3()}; }
  KOKKOS_INLINE_FUNCTION int n3() const { return n1 * n2 > 0 ? int(v.size()) / (n1 * n2) : n3z; }
  KOKKOS_INLINE_FUNCTION int lb(int d = 1) const { return d == 1 ? lo1 : (d == 2 ? lo2 : lo3); }
  KOKKOS_INLINE_FUNCTION int ub(int d = 1) const {
    return d == 1 ? lo1 + n1 - 1 : (d == 2 ? lo2 + n2 - 1 : lo3 + n3() - 1);
  }
  KOKKOS_INLINE_FUNCTION int size(int d = 0) const {
    return d == 0 ? int(v.size()) : (d == 1 ? n1 : (d == 2 ? n2 : n3()));
  }
  KOKKOS_INLINE_FUNCTION bool allocated() const { return !v.empty() || alloc_flag; }
  bool alloc_flag = false;
};

template <class T>
KOKKOS_INLINE_FUNCTION V2<T> rebound(V2<T> a, int lo1, int n1, int lo2) {
  return {a.p, lo1, n1, lo2};
}

}  // namespace col

// devphys::launch_columns with caching, over the interleaved arena: f for columns 0..ncol-1 in equal chunks, `bytes` of arena
// each (device memory, shared with launch_columns). Waits for the kernel. LFRIC_BDEV_PEAK prints the most any column used.
template <class F>
void launch_interleaved(F f, const int ncol, const std::size_t bytes, const char* label) {
  if (ncol < 1) return;
  const std::size_t words = (bytes + 7) / 8;
  const int most = int(std::max<std::size_t>(64, std::min<std::size_t>(16384, (std::size_t(512) << 20) / (words * 8))));
  const int launches = (ncol + most - 1) / most;
  const int chunk = (ncol + launches - 1) / launches;
  void* arena = devphys::device_arena(devarena::interleaved_bytes(chunk, words));
  std::size_t peak = 0;
  for (int first = 0; first < ncol; first += chunk) {
    f.first = first;
    const int n = std::min(chunk, ncol - first);
    devarena::column_launch_interleaved(f, n, arena, words);
    if (std::getenv("LFRIC_BDEV_PEAK")) peak = std::max(peak, devarena::interleaved_peak(arena, n, words));
  }
  devphys::wait();
  if (peak) std::fprintf(stderr, "%s device: interleaved arena peak %zu of %zu bytes, %d columns\n", label, peak * 8, words * 8, ncol);
}

}  // namespace lfric::physics::bdev

#endif  // KOKKOS_ENABLE_CUDA
