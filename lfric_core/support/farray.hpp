// Fortran-style arrays (column-major, arbitrary lower bounds) for the ported
// UM routines. V1/V2/V3 are non-owning views (what a Fortran dummy argument
// is); A1/A2/A3 own their storage and convert to views. Storage is filled with
// a signalling NaN (reals) / 31173 (integers): the reference build's fill for
// uninitialised variables.
#pragma once
#include <initializer_list>

#include <limits>
#include <vector>

#include "support/scratch_alloc.hpp"

namespace lfric::physics {

template <class T>
inline T uninit_value() {
  if constexpr (std::numeric_limits<T>::is_integer) return T(31173);
  else if constexpr (std::numeric_limits<T>::has_signaling_NaN) return std::numeric_limits<T>::signaling_NaN();
  else return T();
}

// Fortran extent of lo:hi (zero when hi < lo).
inline int fext(int lo, int hi) { return hi >= lo ? hi - lo + 1 : 0; }

template <class T>
struct V1 {
  T* p = nullptr;
  int lo = 1;
  int n = 0;  // element count (Fortran size()), 0 when the creator did not set it
  T& operator()(int i) const { return p[i - lo]; }
  // (comorph port) bounds / extents / identity view
  int lb(int = 1) const { return lo; }
  int ub(int = 1) const { return lo + n - 1; }
  int size(int = 0) const { return n; }
  V1 view() const { return *this; }
};

template <class T>
struct V2 {
  T* p = nullptr;
  int lo1 = 1, n1 = 1, lo2 = 1;
  int n2 = 0;  // (comorph port) extent of dim 2 when known
  T& operator()(int i, int k) const { return p[(i - lo1) + std::size_t(k - lo2) * n1]; }
  int lb(int d = 1) const { return d == 1 ? lo1 : lo2; }
  int ub(int d = 1) const { return d == 1 ? lo1 + n1 - 1 : lo2 + n2 - 1; }
  int size(int d = 0) const { return d == 0 ? n1 * n2 : (d == 1 ? n1 : n2); }
  V2 view() const { return *this; }
};

template <class T>
struct V3 {
  T* p = nullptr;
  int lo1 = 1, n1 = 1, lo2 = 1, n2 = 1, lo3 = 1;
  int n3 = 0;  // (comorph port) extent of dim 3 when known
  T& operator()(int i, int j, int k) const {
    return p[(i - lo1) + std::size_t(j - lo2) * n1 + std::size_t(k - lo3) * n1 * n2];
  }
  int lb(int d = 1) const { return d == 1 ? lo1 : (d == 2 ? lo2 : lo3); }
  int ub(int d = 1) const { return d == 1 ? lo1 + n1 - 1 : (d == 2 ? lo2 + n2 - 1 : lo3 + n3 - 1); }
  int size(int d = 0) const { return d == 0 ? n1 * n2 * n3 : (d == 1 ? n1 : (d == 2 ? n2 : n3)); }
  V3 view() const { return *this; }
};

template <class T>
struct V4 {
  T* p = nullptr;
  int lo1 = 1, n1 = 1, lo2 = 1, n2 = 1, lo3 = 1, n3 = 1, lo4 = 1;
  int n4 = 0;  // (comorph port) extent of dim 4 when known
  T& operator()(int i, int j, int k, int l) const {
    return p[(i - lo1) + std::size_t(j - lo2) * n1 + std::size_t(k - lo3) * n1 * n2 +
             std::size_t(l - lo4) * n1 * n2 * n3];
  }
  int lb(int d = 1) const { return d == 1 ? lo1 : (d == 2 ? lo2 : (d == 3 ? lo3 : lo4)); }
  int ub(int d = 1) const {
    return d == 1 ? lo1 + n1 - 1 : (d == 2 ? lo2 + n2 - 1 : (d == 3 ? lo3 + n3 - 1 : lo4 + n4 - 1));
  }
  int size(int d = 0) const { return d == 0 ? n1 * n2 * n3 * n4 : (d == 1 ? n1 : (d == 2 ? n2 : (d == 3 ? n3 : n4))); }
  V4 view() const { return *this; }
};

template <class T>
struct A1 {
  svec<T> v;
  int lo = 1;
  A1() = default;
  A1(int lo_, int hi, T init = uninit_value<T>()) : v(fext(lo_, hi), init), lo(lo_) { alloc_flag = true; }
  T& operator()(int i) { return v[i - lo]; }
  const T& operator()(int i) const { return v[i - lo]; }
  operator V1<T>() { return {v.data(), lo, int(v.size())}; }
  V1<T> view() { return {v.data(), lo, int(v.size())}; }
  int lb(int = 1) const { return lo; }
  int ub(int = 1) const { return lo + int(v.size()) - 1; }
  int size(int = 0) const { return int(v.size()); }
  bool allocated() const { return !v.empty() || alloc_flag; }
  bool alloc_flag = false;  // (comorph port) allocated with zero size
};

// A1 holding the given values, lower bound 1 (an array constructor for a rank-1 derived-type component)
template <class T>
A1<T> a1_of(std::initializer_list<T> xs) {
  A1<T> a(1, int(xs.size()));
  int i = 1;
  for (const T& x : xs) a(i++) = x;
  return a;
}

template <class T>
struct A2 {
  svec<T> v;
  int lo1 = 1, n1 = 1, lo2 = 1;
  A2() = default;
  A2(int lo1_, int hi1, int lo2_, int hi2, T init = uninit_value<T>())
      : v(std::size_t(fext(lo1_, hi1)) * fext(lo2_, hi2), init), lo1(lo1_), n1(fext(lo1_, hi1)), lo2(lo2_),
        n2z(fext(lo2_, hi2)) { alloc_flag = true; }
  T& operator()(int i, int k) { return v[(i - lo1) + std::size_t(k - lo2) * n1]; }
  operator V2<T>() { return {v.data(), lo1, n1, lo2, n2()}; }
  V2<T> view() { return {v.data(), lo1, n1, lo2, n2()}; }
  int n2() const { return n1 > 0 ? int(v.size()) / n1 : n2z; }
  int n2z = 0;  // the second extent, kept for a zero-size first one (Fortran size(a, 2) of a(0, m) is m)
  int lb(int d = 1) const { return d == 1 ? lo1 : lo2; }
  int ub(int d = 1) const { return d == 1 ? lo1 + n1 - 1 : lo2 + n2() - 1; }
  int size(int d = 0) const { return d == 0 ? int(v.size()) : (d == 1 ? n1 : n2()); }
  bool allocated() const { return !v.empty() || alloc_flag; }
  bool alloc_flag = false;
};

template <class T>
struct A3 {
  svec<T> v;
  int lo1 = 1, n1 = 1, lo2 = 1, n2 = 1, lo3 = 1;
  A3() = default;
  A3(int lo1_, int hi1, int lo2_, int hi2, int lo3_, int hi3, T init = uninit_value<T>())
      : v(std::size_t(fext(lo1_, hi1)) * fext(lo2_, hi2) * fext(lo3_, hi3), init),
        lo1(lo1_), n1(fext(lo1_, hi1)), lo2(lo2_), n2(fext(lo2_, hi2)), lo3(lo3_), n3z(fext(lo3_, hi3)) { alloc_flag = true; }
  T& operator()(int i, int j, int k) { return v[(i - lo1) + std::size_t(j - lo2) * n1 + std::size_t(k - lo3) * n1 * n2]; }
  operator V3<T>() { return {v.data(), lo1, n1, lo2, n2, lo3, n3()}; }
  V3<T> view() { return {v.data(), lo1, n1, lo2, n2, lo3, n3()}; }
  int n3() const { return n1 * n2 > 0 ? int(v.size()) / (n1 * n2) : n3z; }
  int n3z = 0;  // the third extent, kept for a zero-size leading one
  int lb(int d = 1) const { return d == 1 ? lo1 : (d == 2 ? lo2 : lo3); }
  int ub(int d = 1) const { return d == 1 ? lo1 + n1 - 1 : (d == 2 ? lo2 + n2 - 1 : lo3 + n3() - 1); }
  int size(int d = 0) const { return d == 0 ? int(v.size()) : (d == 1 ? n1 : (d == 2 ? n2 : n3())); }
  bool allocated() const { return !v.empty() || alloc_flag; }
  bool alloc_flag = false;
};

template <class T>
struct A4 {
  svec<T> v;
  int lo1 = 1, n1 = 1, lo2 = 1, n2 = 1, lo3 = 1, n3 = 1, lo4 = 1;
  A4() = default;
  A4(int lo1_, int hi1, int lo2_, int hi2, int lo3_, int hi3, int lo4_, int hi4, T init = uninit_value<T>())
      : v(std::size_t(fext(lo1_, hi1)) * fext(lo2_, hi2) * fext(lo3_, hi3) * fext(lo4_, hi4), init),
        lo1(lo1_), n1(fext(lo1_, hi1)), lo2(lo2_), n2(fext(lo2_, hi2)), lo3(lo3_), n3(fext(lo3_, hi3)), lo4(lo4_),
        n4z(fext(lo4_, hi4)) { alloc_flag = true; }
  T& operator()(int i, int j, int k, int l) {
    return v[(i - lo1) + std::size_t(j - lo2) * n1 + std::size_t(k - lo3) * n1 * n2 + std::size_t(l - lo4) * n1 * n2 * n3];
  }
  operator V4<T>() { return {v.data(), lo1, n1, lo2, n2, lo3, n3, lo4, n4()}; }
  V4<T> view() { return {v.data(), lo1, n1, lo2, n2, lo3, n3, lo4, n4()}; }
  int n4() const { return n1 * n2 * n3 > 0 ? int(v.size()) / (n1 * n2 * n3) : n4z; }
  int n4z = 0;  // the fourth extent, kept for a zero-size leading one
  int lb(int d = 1) const { return d == 1 ? lo1 : (d == 2 ? lo2 : (d == 3 ? lo3 : lo4)); }
  int ub(int d = 1) const {
    return d == 1 ? lo1 + n1 - 1 : (d == 2 ? lo2 + n2 - 1 : (d == 3 ? lo3 + n3 - 1 : lo4 + n4() - 1));
  }
  int size(int d = 0) const { return d == 0 ? int(v.size()) : (d == 1 ? n1 : (d == 2 ? n2 : (d == 3 ? n3 : n4()))); }
  bool allocated() const { return !v.empty() || alloc_flag; }
  bool alloc_flag = false;
};

// A view of the same memory with other bounds (a dummy argument declared
// with different bounds than the actual argument).
// Rank 5 (UKCA photolysis environment fields).
template <class T>
struct V5 {
  T* p = nullptr;
  int lo[5] = {1, 1, 1, 1, 1}, n[5] = {1, 1, 1, 1, 0};
  T& operator()(int i, int j, int k, int l, int m) const {
    return p[(i - lo[0]) + std::size_t(n[0]) * ((j - lo[1]) + std::size_t(n[1]) * ((k - lo[2]) + std::size_t(n[2]) * ((l - lo[3]) + std::size_t(n[3]) * (m - lo[4]))))];
  }
  int lb(int d = 1) const { return lo[d - 1]; }
  int ub(int d = 1) const { return lo[d - 1] + n[d - 1] - 1; }
  int size(int d = 0) const { return d == 0 ? n[0] * n[1] * n[2] * n[3] * n[4] : n[d - 1]; }
  V5 view() const { return *this; }
};

template <class T>
struct A5 {
  svec<T> v;
  int lo[5] = {1, 1, 1, 1, 1}, n[5] = {0, 0, 0, 0, 0};
  A5() = default;
  A5(int l1, int h1, int l2, int h2, int l3, int h3, int l4, int h4, int l5, int h5, T init = uninit_value<T>())
      : v(std::size_t(fext(l1, h1)) * fext(l2, h2) * fext(l3, h3) * fext(l4, h4) * fext(l5, h5), init),
        lo{l1, l2, l3, l4, l5}, n{fext(l1, h1), fext(l2, h2), fext(l3, h3), fext(l4, h4), fext(l5, h5)} { alloc_flag = true; }
  T& operator()(int i, int j, int k, int l, int m) { return view()(i, j, k, l, m); }
  V5<T> view() { V5<T> w; w.p = v.data(); for (int d = 0; d < 5; ++d) { w.lo[d] = lo[d]; w.n[d] = n[d]; } return w; }
  operator V5<T>() { return view(); }
  int lb(int d = 1) const { return lo[d - 1]; }
  int ub(int d = 1) const { return lo[d - 1] + n[d - 1] - 1; }
  int size(int d = 0) const { return d == 0 ? int(v.size()) : n[d - 1]; }
  bool allocated() const { return !v.empty() || alloc_flag; }
  bool alloc_flag = false;
};

template <class T>
inline V2<T> rebound(V2<T> a, int lo1, int n1, int lo2) { return {a.p, lo1, n1, lo2}; }

}  // namespace lfric::physics
