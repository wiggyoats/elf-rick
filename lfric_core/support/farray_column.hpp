// The Fortran-style arrays of farray.hpp for code that runs one column per CUDA thread, over the interleaved storage of
// dev_column.hpp (CUDA builds only): the same types (V1..V4 views, A1..A4 owning arrays, B1, bounds and signalling-NaN fill as the
// host's) in namespace lfric::physics::colarr. Generated device code (tools/gen_surface_device.py) uses them in place of the host's.
//
//   * An array of one element (most of them: one point per thread) lives in the object, so on the thread's stack; a longer one in the
//     arena, element i of the 32 threads of a warp side by side.
//   * eptr is the pointer both kinds give: p[i] is element i of an arena array, and element 0 of an array of one element. Views hold
//     it, so the translated code's pointer arithmetic on them (a.p + offset, {&a(1, k), 1}) keeps its meaning. at(...) is the host
//     code's &a(...).
//   * No release per array: the function's ColumnScope returns what it allocated. An array that must outlive the function that fills
//     it has to be allocated by the caller, so arrays cannot be copied, only moved into an empty one or a member.
//   * GV2 is a view of a whole-domain host field in device memory (contiguous, read only), not of a column's array.
#pragma once

#include <Kokkos_Core.hpp>

#include <cstddef>
#include <cstdint>
#include <limits>
#include <type_traits>

#include "support/dev_column.hpp"

#ifdef KOKKOS_ENABLE_CUDA

namespace lfric::physics::colarr {

template <class T>
KOKKOS_INLINE_FUNCTION T uninit_value() {
  if constexpr (std::numeric_limits<T>::is_integer) return T(31173);
  else if constexpr (std::numeric_limits<T>::has_signaling_NaN) return std::numeric_limits<T>::signaling_NaN();
  else return T();
}

KOKKOS_INLINE_FUNCTION int fext(int lo, int hi) { return hi >= lo ? hi - lo + 1 : 0; }

template <class T>
class eptr {
 public:
  eptr() = default;
  KOKKOS_INLINE_FUNCTION eptr(std::nullptr_t) {}
  KOKKOS_INLINE_FUNCTION explicit eptr(T* p) : p_(p) {}
  template <class U, class = std::enable_if_t<std::is_same_v<const U, T>>>
  KOKKOS_INLINE_FUNCTION eptr(const eptr<U>& o) : p_(o.get()) {}  // to pointer to const
  KOKKOS_INLINE_FUNCTION T& operator[](std::ptrdiff_t i) const { return p_[i * std::ptrdiff_t(devarena::element_stride<T>)]; }
  KOKKOS_INLINE_FUNCTION eptr operator+(std::ptrdiff_t i) const { return eptr(p_ + i * std::ptrdiff_t(devarena::element_stride<T>)); }
  KOKKOS_INLINE_FUNCTION explicit operator bool() const { return p_ != nullptr; }
  KOKKOS_INLINE_FUNCTION bool operator==(std::nullptr_t) const { return p_ == nullptr; }
  KOKKOS_INLINE_FUNCTION T* get() const { return p_; }

 private:
  T* p_ = nullptr;
};

// Bounds are 16-bit in the views and the arrays: a view is 16 bytes (24 with three or four dimensions) in place of the host's 32 to
// 40, which counts because both live on the thread's stack and long lists of views are passed by value. A longer array stops the kernel.
KOKKOS_INLINE_FUNCTION std::int16_t short_bound(int x) {
  if (x > 32767 || x < -32768) devarena::fail();
  return std::int16_t(x);
}

// (constructors, as the host's views are aggregates: {p, lo, n} with ints would narrow)
template <class T>
struct V1 {
  eptr<T> p{};
  std::int16_t lo = 1, n = 0;
  V1() = default;
  KOKKOS_INLINE_FUNCTION V1(eptr<T> p_, int lo_ = 1, int n_ = 0) : p(p_), lo(short_bound(lo_)), n(short_bound(n_)) {}
  KOKKOS_INLINE_FUNCTION T& operator()(int i) const { return p[i - lo]; }
  KOKKOS_INLINE_FUNCTION eptr<T> at(int i) const { return p + (i - lo); }
  KOKKOS_INLINE_FUNCTION V1 view() const { return *this; }
};

template <class T>
struct V2 {
  eptr<T> p{};
  std::int16_t lo1 = 1, n1 = 1, lo2 = 1, n2 = 0;
  V2() = default;
  KOKKOS_INLINE_FUNCTION V2(eptr<T> p_, int lo1_ = 1, int n1_ = 1, int lo2_ = 1, int n2_ = 0)
      : p(p_), lo1(short_bound(lo1_)), n1(short_bound(n1_)), lo2(short_bound(lo2_)), n2(short_bound(n2_)) {}
  KOKKOS_INLINE_FUNCTION T& operator()(int i, int k) const { return p[(i - lo1) + std::ptrdiff_t(k - lo2) * n1]; }
  KOKKOS_INLINE_FUNCTION eptr<T> at(int i, int k) const { return p + ((i - lo1) + std::ptrdiff_t(k - lo2) * n1); }
  KOKKOS_INLINE_FUNCTION V2 view() const { return *this; }
};

template <class T>
struct V3 {
  eptr<T> p{};
  std::int16_t lo1 = 1, n1 = 1, lo2 = 1, n2 = 1, lo3 = 1, n3 = 0;
  V3() = default;
  KOKKOS_INLINE_FUNCTION V3(eptr<T> p_, int lo1_ = 1, int n1_ = 1, int lo2_ = 1, int n2_ = 1, int lo3_ = 1, int n3_ = 0)
      : p(p_), lo1(short_bound(lo1_)), n1(short_bound(n1_)), lo2(short_bound(lo2_)), n2(short_bound(n2_)), lo3(short_bound(lo3_)),
        n3(short_bound(n3_)) {}
  KOKKOS_INLINE_FUNCTION std::ptrdiff_t index(int i, int j, int k) const {
    return (i - lo1) + std::ptrdiff_t(j - lo2) * n1 + std::ptrdiff_t(k - lo3) * n1 * n2;
  }
  KOKKOS_INLINE_FUNCTION T& operator()(int i, int j, int k) const { return p[index(i, j, k)]; }
  KOKKOS_INLINE_FUNCTION eptr<T> at(int i, int j, int k) const { return p + index(i, j, k); }
  KOKKOS_INLINE_FUNCTION V3 view() const { return *this; }
};

template <class T>
struct V4 {
  eptr<T> p{};
  std::int16_t lo1 = 1, n1 = 1, lo2 = 1, n2 = 1, lo3 = 1, n3 = 1, lo4 = 1, n4 = 0;
  V4() = default;
  KOKKOS_INLINE_FUNCTION V4(eptr<T> p_, int lo1_ = 1, int n1_ = 1, int lo2_ = 1, int n2_ = 1, int lo3_ = 1, int n3_ = 1, int lo4_ = 1,
                            int n4_ = 0)
      : p(p_), lo1(short_bound(lo1_)), n1(short_bound(n1_)), lo2(short_bound(lo2_)), n2(short_bound(n2_)), lo3(short_bound(lo3_)),
        n3(short_bound(n3_)), lo4(short_bound(lo4_)), n4(short_bound(n4_)) {}
  KOKKOS_INLINE_FUNCTION T& operator()(int i, int j, int k, int l) const {
    return p[(i - lo1) + std::ptrdiff_t(j - lo2) * n1 + std::ptrdiff_t(k - lo3) * n1 * n2 + std::ptrdiff_t(l - lo4) * n1 * n2 * n3];
  }
  KOKKOS_INLINE_FUNCTION V4 view() const { return *this; }
};

// a with other lower bounds (farray.hpp's rebound).
template <class T>
KOKKOS_INLINE_FUNCTION V2<T> rebound(V2<T> a, int lo1, int n1, int lo2) { return {a.p, lo1, n1, lo2}; }

// A whole-domain field (n1 cells, one level) in device memory, contiguous.
template <class T>
struct GV2 {
  const T* p = nullptr;
  int n1 = 0;
  KOKKOS_INLINE_FUNCTION const T& operator()(int i, int k) const { return p[(i - 1) + std::ptrdiff_t(k - 1) * n1]; }
  KOKKOS_INLINE_FUNCTION GV2 view() const { return *this; }
};

// The storage of the owning arrays: 8 bytes, the element itself or the arena pointer. The array knows its size and passes it.
template <class T>
class Store {
 public:
  Store() = default;
  KOKKOS_INLINE_FUNCTION Store(int n, T init) {
    if (n == 1) {
      one_ = init;
    } else if (n > 1) {
      p_ = devarena::col_array<T>(std::size_t(n));
      for (int i = 0; i < n; ++i) p_[i * std::ptrdiff_t(devarena::element_stride<T>)] = init;
    }
  }
  Store(const Store&) = delete;
  Store& operator=(const Store&) = delete;
  Store(Store&&) = default;  // (a union's: its bytes)
  Store& operator=(Store&&) = default;
  KOKKOS_INLINE_FUNCTION eptr<T> data(int n) { return eptr<T>(n == 1 ? &one_ : p_); }
  KOKKOS_INLINE_FUNCTION T& ref(int n, std::ptrdiff_t i) { return n == 1 ? one_ : p_[i * std::ptrdiff_t(devarena::element_stride<T>)]; }
  KOKKOS_INLINE_FUNCTION const T& ref(int n, std::ptrdiff_t i) const {
    return n == 1 ? one_ : p_[i * std::ptrdiff_t(devarena::element_stride<T>)];
  }

 private:
  union {
    T* p_ = nullptr;
    T one_;
  };
};

// A 0-based work array (std::vector<T> x(n) on the host).
template <class T>
class Buf {
 public:
  KOKKOS_INLINE_FUNCTION explicit Buf(int n, T init = T()) : v_(n, init), n_(n) {}
  KOKKOS_INLINE_FUNCTION eptr<T> data() { return v_.data(n_); }
  KOKKOS_INLINE_FUNCTION T& operator[](std::ptrdiff_t i) { return v_.ref(n_, i); }
  KOKKOS_INLINE_FUNCTION const T& operator[](std::ptrdiff_t i) const { return v_.ref(n_, i); }

 private:
  Store<T> v_;
  int n_;
};

template <class T>
struct A1 {
  Store<T> v;
  std::int16_t lo = 1, n = 0;
  A1() = default;
  KOKKOS_INLINE_FUNCTION A1(int lo_, int hi, T init = uninit_value<T>())
      : v(fext(lo_, hi), init), lo(short_bound(lo_)), n(short_bound(fext(lo_, hi))) {}
  KOKKOS_INLINE_FUNCTION int size() const { return n; }
  KOKKOS_INLINE_FUNCTION eptr<T> data() { return v.data(size()); }
  KOKKOS_INLINE_FUNCTION T& operator()(int i) { return v.ref(size(), i - lo); }
  KOKKOS_INLINE_FUNCTION const T& operator()(int i) const { return v.ref(size(), i - lo); }
  KOKKOS_INLINE_FUNCTION eptr<T> at(int i) { return data() + (i - lo); }
  KOKKOS_INLINE_FUNCTION V1<T> view() { return {data(), lo, n}; }
  KOKKOS_INLINE_FUNCTION operator V1<T>() { return view(); }
};

template <class T>
struct A2 {
  Store<T> v;
  std::int16_t lo1 = 1, n1 = 1, lo2 = 1, n2 = 0;
  A2() = default;
  KOKKOS_INLINE_FUNCTION A2(int lo1_, int hi1, int lo2_, int hi2, T init = uninit_value<T>())
      : v(fext(lo1_, hi1) * fext(lo2_, hi2), init), lo1(short_bound(lo1_)), n1(short_bound(fext(lo1_, hi1))),
        lo2(short_bound(lo2_)), n2(short_bound(fext(lo2_, hi2))) {}
  KOKKOS_INLINE_FUNCTION int size() const { return int(n1) * n2; }
  KOKKOS_INLINE_FUNCTION eptr<T> data() { return v.data(size()); }
  KOKKOS_INLINE_FUNCTION T& operator()(int i, int k) { return v.ref(size(), (i - lo1) + std::ptrdiff_t(k - lo2) * n1); }
  KOKKOS_INLINE_FUNCTION eptr<T> at(int i, int k) { return data() + ((i - lo1) + std::ptrdiff_t(k - lo2) * n1); }
  KOKKOS_INLINE_FUNCTION V2<T> view() { return {data(), lo1, n1, lo2, n2}; }
  KOKKOS_INLINE_FUNCTION operator V2<T>() { return view(); }
  // The values of an array of the same shape (a Fortran assignment to an allocated array).
  KOKKOS_INLINE_FUNCTION void copy_values(A2& o) {
    if (n1 != o.n1 || n2 != o.n2) devarena::fail();
    for (int i = 0; i < size(); ++i) v.ref(size(), i) = o.v.ref(size(), i);
  }
};

template <class T>
struct A3 {
  Store<T> v;
  std::int16_t lo1 = 1, n1 = 1, lo2 = 1, n2 = 1, lo3 = 1, n3 = 0;
  A3() = default;
  KOKKOS_INLINE_FUNCTION A3(int lo1_, int hi1, int lo2_, int hi2, int lo3_, int hi3, T init = uninit_value<T>())
      : v(fext(lo1_, hi1) * fext(lo2_, hi2) * fext(lo3_, hi3), init), lo1(short_bound(lo1_)), n1(short_bound(fext(lo1_, hi1))),
        lo2(short_bound(lo2_)), n2(short_bound(fext(lo2_, hi2))), lo3(short_bound(lo3_)), n3(short_bound(fext(lo3_, hi3))) {}
  KOKKOS_INLINE_FUNCTION int size() const { return int(n1) * n2 * n3; }
  KOKKOS_INLINE_FUNCTION eptr<T> data() { return v.data(size()); }
  KOKKOS_INLINE_FUNCTION T& operator()(int i, int j, int k) { return v.ref(size(), view_index(i, j, k)); }
  KOKKOS_INLINE_FUNCTION eptr<T> at(int i, int j, int k) { return data() + view_index(i, j, k); }
  KOKKOS_INLINE_FUNCTION V3<T> view() { return {data(), lo1, n1, lo2, n2, lo3, n3}; }
  KOKKOS_INLINE_FUNCTION operator V3<T>() { return view(); }
  KOKKOS_INLINE_FUNCTION std::ptrdiff_t view_index(int i, int j, int k) const {
    return (i - lo1) + std::ptrdiff_t(j - lo2) * n1 + std::ptrdiff_t(k - lo3) * n1 * n2;
  }
};

template <class T>
struct A4 {
  Store<T> v;
  std::int16_t lo1 = 1, n1 = 1, lo2 = 1, n2 = 1, lo3 = 1, n3 = 1, lo4 = 1, n4 = 0;
  A4() = default;
  KOKKOS_INLINE_FUNCTION A4(int lo1_, int hi1, int lo2_, int hi2, int lo3_, int hi3, int lo4_, int hi4, T init = uninit_value<T>())
      : v(fext(lo1_, hi1) * fext(lo2_, hi2) * fext(lo3_, hi3) * fext(lo4_, hi4), init), lo1(short_bound(lo1_)),
        n1(short_bound(fext(lo1_, hi1))), lo2(short_bound(lo2_)), n2(short_bound(fext(lo2_, hi2))), lo3(short_bound(lo3_)),
        n3(short_bound(fext(lo3_, hi3))), lo4(short_bound(lo4_)), n4(short_bound(fext(lo4_, hi4))) {}
  KOKKOS_INLINE_FUNCTION int size() const { return int(n1) * n2 * n3 * n4; }
  KOKKOS_INLINE_FUNCTION eptr<T> data() { return v.data(size()); }
  KOKKOS_INLINE_FUNCTION V4<T> view() { return {data(), lo1, n1, lo2, n2, lo3, n3, lo4, n4}; }
  KOKKOS_INLINE_FUNCTION operator V4<T>() { return view(); }
  KOKKOS_INLINE_FUNCTION T& operator()(int i, int j, int k, int l) {
    return v.ref(size(), (i - lo1) + std::ptrdiff_t(j - lo2) * n1 + std::ptrdiff_t(k - lo3) * n1 * n2 +
                             std::ptrdiff_t(l - lo4) * n1 * n2 * n3);
  }
};

// Logical arrays (land_state.hpp's B1).
struct B1 : A1<bool> {
  B1() = default;
  KOKKOS_INLINE_FUNCTION B1(int n, bool init) : A1<bool>(1, n, init) {}
};

// A module variable that is a std::vector or std::array on the host, as a constant of fixed capacity on the device.
template <class T, int N>
struct Table {
  T v[N];
  int n;
  KOKKOS_INLINE_FUNCTION const T& operator[](std::size_t i) const { return v[i]; }
  KOKKOS_INLINE_FUNCTION std::size_t size() const { return std::size_t(n); }
  KOKKOS_INLINE_FUNCTION bool has(const T& x) const {
    for (int i = 0; i < n; ++i)
      if (v[i] == x) return true;
    return false;
  }
};
// The host's values (host code). fits() must hold.
template <class T, int N, class H>
Table<T, N> table_of(const H& h) {
  Table<T, N> t{};
  t.n = int(h.size());
  for (int i = 0; i < t.n && i < N; ++i) t.v[i] = h[std::size_t(i)];
  return t;
}

}  // namespace lfric::physics::colarr

#endif  // KOKKOS_ENABLE_CUDA
