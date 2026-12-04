// Fortran-style arrays (column-major, arbitrary lower bounds) for the ported
// UM routines. V1/V2/V3 are non-owning views (what a Fortran dummy argument
// is); A1/A2/A3 own their storage and convert to views. Storage is filled with
// a signalling NaN (reals) / 31173 (integers): the reference build's fill for
// uninitialised variables.
#pragma once

#include <limits>
#include <vector>

namespace lfric::physics {

template <class T>
inline T uninit_value() {
  if constexpr (std::numeric_limits<T>::is_integer) return T(31173);
  else if constexpr (std::numeric_limits<T>::has_signaling_NaN) return std::numeric_limits<T>::signaling_NaN();
  else return T();
}

template <class T>
struct V1 {
  T* p = nullptr;
  int lo = 1;
  T& operator()(int i) const { return p[i - lo]; }
};

template <class T>
struct V2 {
  T* p = nullptr;
  int lo1 = 1, n1 = 1, lo2 = 1;
  T& operator()(int i, int k) const { return p[(i - lo1) + std::size_t(k - lo2) * n1]; }
};

template <class T>
struct V3 {
  T* p = nullptr;
  int lo1 = 1, n1 = 1, lo2 = 1, n2 = 1, lo3 = 1;
  T& operator()(int i, int j, int k) const {
    return p[(i - lo1) + std::size_t(j - lo2) * n1 + std::size_t(k - lo3) * n1 * n2];
  }
};

template <class T>
struct V4 {
  T* p = nullptr;
  int lo1 = 1, n1 = 1, lo2 = 1, n2 = 1, lo3 = 1, n3 = 1, lo4 = 1;
  T& operator()(int i, int j, int k, int l) const {
    return p[(i - lo1) + std::size_t(j - lo2) * n1 + std::size_t(k - lo3) * n1 * n2 +
             std::size_t(l - lo4) * n1 * n2 * n3];
  }
};

template <class T>
struct A1 {
  std::vector<T> v;
  int lo = 1;
  A1() = default;
  A1(int lo_, int hi, T init = uninit_value<T>()) : v(hi - lo_ + 1, init), lo(lo_) {}
  T& operator()(int i) { return v[i - lo]; }
  const T& operator()(int i) const { return v[i - lo]; }
  operator V1<T>() { return {v.data(), lo}; }
  V1<T> view() { return {v.data(), lo}; }
};

template <class T>
struct A2 {
  std::vector<T> v;
  int lo1 = 1, n1 = 1, lo2 = 1;
  A2() = default;
  A2(int lo1_, int hi1, int lo2_, int hi2, T init = uninit_value<T>())
      : v(std::size_t(hi1 - lo1_ + 1) * (hi2 - lo2_ + 1), init), lo1(lo1_), n1(hi1 - lo1_ + 1), lo2(lo2_) {}
  T& operator()(int i, int k) { return v[(i - lo1) + std::size_t(k - lo2) * n1]; }
  operator V2<T>() { return {v.data(), lo1, n1, lo2}; }
  V2<T> view() { return {v.data(), lo1, n1, lo2}; }
};

template <class T>
struct A3 {
  std::vector<T> v;
  int lo1 = 1, n1 = 1, lo2 = 1, n2 = 1, lo3 = 1;
  A3() = default;
  A3(int lo1_, int hi1, int lo2_, int hi2, int lo3_, int hi3, T init = uninit_value<T>())
      : v(std::size_t(hi1 - lo1_ + 1) * (hi2 - lo2_ + 1) * (hi3 - lo3_ + 1), init),
        lo1(lo1_), n1(hi1 - lo1_ + 1), lo2(lo2_), n2(hi2 - lo2_ + 1), lo3(lo3_) {}
  T& operator()(int i, int j, int k) { return v[(i - lo1) + std::size_t(j - lo2) * n1 + std::size_t(k - lo3) * n1 * n2]; }
  operator V3<T>() { return {v.data(), lo1, n1, lo2, n2, lo3}; }
  V3<T> view() { return {v.data(), lo1, n1, lo2, n2, lo3}; }
};

template <class T>
struct A4 {
  std::vector<T> v;
  int lo1 = 1, n1 = 1, lo2 = 1, n2 = 1, lo3 = 1, n3 = 1, lo4 = 1;
  A4() = default;
  A4(int lo1_, int hi1, int lo2_, int hi2, int lo3_, int hi3, int lo4_, int hi4, T init = uninit_value<T>())
      : v(std::size_t(hi1 - lo1_ + 1) * (hi2 - lo2_ + 1) * (hi3 - lo3_ + 1) * (hi4 - lo4_ + 1), init),
        lo1(lo1_), n1(hi1 - lo1_ + 1), lo2(lo2_), n2(hi2 - lo2_ + 1), lo3(lo3_), n3(hi3 - lo3_ + 1), lo4(lo4_) {}
  T& operator()(int i, int j, int k, int l) {
    return v[(i - lo1) + std::size_t(j - lo2) * n1 + std::size_t(k - lo3) * n1 * n2 + std::size_t(l - lo4) * n1 * n2 * n3];
  }
  operator V4<T>() { return {v.data(), lo1, n1, lo2, n2, lo3, n3, lo4}; }
  V4<T> view() { return {v.data(), lo1, n1, lo2, n2, lo3, n3, lo4}; }
};

// A view of the same memory with other bounds (a dummy argument declared
// with different bounds than the actual argument).
template <class T>
inline V2<T> rebound(V2<T> a, int lo1, int n1, int lo2) { return {a.p, lo1, n1, lo2}; }

}  // namespace lfric::physics
