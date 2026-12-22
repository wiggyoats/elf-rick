// The Fortran-style arrays of farray.hpp for code that runs one column per CUDA thread (CUDA builds only): the same
// types (V1..V3 views, A1..A3 owning arrays, bounds and signalling-NaN fill as the host's) in namespace
// lfric::physics::bdev, callable from the device, with their storage in the thread's arena (support/dev_arena.hpp).
// The generated device copy of the boundary layer (tools/gen_bl_device.py) uses them in place of the host's.
#pragma once

#include <Kokkos_Core.hpp>

#include <cstddef>
#include <limits>

#include "support/dev_arena.hpp"

#ifdef KOKKOS_ENABLE_CUDA

namespace lfric::physics::bdev {

// A movable arena vector (dev_arena.hpp's dvec cannot be moved: the host arrays are assigned from temporaries).
template <class T>
class dvec {
 public:
  KOKKOS_INLINE_FUNCTION dvec() {}
  KOKKOS_INLINE_FUNCTION explicit dvec(std::size_t n, T v = T()) { assign(n, v); }
  dvec(const dvec&) = delete;
  dvec& operator=(const dvec&) = delete;
  KOKKOS_INLINE_FUNCTION dvec(dvec&& o) : p_(o.p_), n_(o.n_) {
    o.p_ = nullptr;
    o.n_ = 0;
  }
  KOKKOS_INLINE_FUNCTION dvec& operator=(dvec&& o) {
    if (this != &o) {
      free_();
      p_ = o.p_;
      n_ = o.n_;
      o.p_ = nullptr;
      o.n_ = 0;
    }
    return *this;
  }
  KOKKOS_INLINE_FUNCTION ~dvec() { free_(); }
  KOKKOS_INLINE_FUNCTION void assign(std::size_t n, T v) {
    free_();
    n_ = n;
    if (n > 0) {
      p_ = static_cast<T*>(devarena::detail::alloc(n * sizeof(T)));
      for (std::size_t i = 0; i < n; ++i) p_[i] = v;
    }
  }
  KOKKOS_INLINE_FUNCTION T* data() { return p_; }
  KOKKOS_INLINE_FUNCTION const T* data() const { return p_; }
  KOKKOS_INLINE_FUNCTION T& operator[](std::size_t i) { return p_[i]; }
  KOKKOS_INLINE_FUNCTION const T& operator[](std::size_t i) const { return p_[i]; }
  KOKKOS_INLINE_FUNCTION std::size_t size() const { return n_; }
  KOKKOS_INLINE_FUNCTION bool empty() const { return n_ == 0; }

 private:
  KOKKOS_INLINE_FUNCTION void free_() {
    if (p_) devarena::detail::release(p_, n_ * sizeof(T));
    p_ = nullptr;
    n_ = 0;
  }
  T* p_ = nullptr;
  std::size_t n_ = 0;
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
  KOKKOS_INLINE_FUNCTION T& operator()(int i) const { return p[i - lo]; }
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
  KOKKOS_INLINE_FUNCTION T& operator()(int i, int k) const { return p[(i - lo1) + std::size_t(k - lo2) * n1]; }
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
    return p[(i - lo1) + std::size_t(j - lo2) * n1 + std::size_t(k - lo3) * n1 * n2];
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

}  // namespace lfric::physics::bdev

#endif  // KOKKOS_ENABLE_CUDA
