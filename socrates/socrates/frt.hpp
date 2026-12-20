// Runtime for the SOCRATES routines translated by f2c_soc.py (lfric_apps science/physics_schemes/f2c):
// Fortran arrays of any rank with arbitrary lower bounds (Fa: a strided view,
// what a Fortran dummy argument or pointer is; Fal: an allocatable array that
// owns its storage) and a few Fortran intrinsics.
// Define FRT_CHECK to bounds-check every element access.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "support/fortran.hpp"
#include "support/farray.hpp"  // uninit_value
#include "support/f2c_rt.hpp"  // lg

namespace lfric::physics {

struct Ix { int i; };                    // a scalar subscript in a section
struct Rg { int lo, hi, st; };           // a triplet lo:hi:st in a section
inline Ix IX(int i) { return {i}; }
inline Rg RG(int lo, int hi, int st = 1) { return {lo, hi, st}; }

template <class T> struct frt_fill {
  static T value() { return uninit_value<T>(); }
};
template <class T> inline T frt_uninit() {
  if constexpr (std::is_arithmetic_v<T>) return uninit_value<T>(); else return T();
}

template <class T, int N>
struct Fa {
  T* p = nullptr;
  int lo[N];
  int ext[N];
  long str[N];

  Fa() { for (int k = 0; k < N; ++k) { lo[k] = 1; ext[k] = 0; str[k] = 0; } }
  // contiguous memory with bounds lo1, hi1, lo2, hi2, ...
  template <class... B, class = std::enable_if_t<(sizeof...(B) == 2 * N && N > 0)>>
  Fa(T* p_, B... b) : p(p_) {
    int bb[2 * N] = {int(b)...};
    long s = 1;
    for (int k = 0; k < N; ++k) {
      lo[k] = bb[2 * k];
      ext[k] = std::max(0, bb[2 * k + 1] - bb[2 * k] + 1);
      str[k] = s;
      s *= ext[k];
    }
  }
  bool present() const { return p != nullptr; }
  bool allocated() const { return p != nullptr; }
  long size() const { long n = 1; for (int k = 0; k < N; ++k) n *= ext[k]; return N ? n : 0; }
  int lbound(int d) const { return lo[d - 1]; }
  int ubound(int d) const { return lo[d - 1] + ext[d - 1] - 1; }
  int extent(int d) const { return ext[d - 1]; }

  template <class... I>
  T& operator()(I... i) const {
    static_assert(sizeof...(I) == N);
    int ii[N] = {int(i)...};
    long off = 0;
    for (int k = 0; k < N; ++k) {
#ifdef FRT_CHECK
      if (ii[k] < lo[k] || ii[k] >= lo[k] + ext[k]) throw std::runtime_error("frt: subscript out of bounds (dim " + std::to_string(k + 1) + ": " + std::to_string(ii[k]) + " not in " + std::to_string(lo[k]) + ":" + std::to_string(lo[k] + ext[k] - 1) + ")");
#endif
      off += long(ii[k] - lo[k]) * str[k];
    }
    return p[off];
  }
  // positional (1-based) element access, as in an elementwise array operation
  template <class... I>
  T& at(I... i) const {
    static_assert(sizeof...(I) == N);
    int ii[N] = {int(i)...};
    long off = 0;
    for (int k = 0; k < N; ++k) {
#ifdef FRT_CHECK
      if (ii[k] < 1 || ii[k] > ext[k]) throw std::runtime_error("frt: elementwise index out of bounds");
#endif
      off += long(ii[k] - 1) * str[k];
    }
    return p[off];
  }
  // same memory, new lower bounds
  template <class... B>
  Fa rebase(B... b) const {
    Fa r = *this;
    int bb[N] = {int(b)...};
    for (int k = 0; k < N; ++k) r.lo[k] = bb[k];
    return r;
  }
  // a section; scalar subscripts (Ix) drop a dimension, triplets (Rg) keep one (lower bound 1)
  template <int M, class... S>
  Fa<T, M> sec(S... s) const {
    static_assert(sizeof...(S) == N);
    Fa<T, M> r;
    r.p = p;
    long off = 0;
    int m = 0, k = 0;
    auto one = [&](auto x) {
      if constexpr (std::is_same_v<decltype(x), Ix>) {
#ifdef FRT_CHECK
        if (x.i < lo[k] || x.i >= lo[k] + ext[k]) throw std::runtime_error("frt: section subscript out of bounds");
#endif
        off += long(x.i - lo[k]) * str[k];
      } else {
        int n = x.st > 0 ? (x.hi >= x.lo ? (x.hi - x.lo) / x.st + 1 : 0) : (x.lo >= x.hi ? (x.lo - x.hi) / (-x.st) + 1 : 0);
#ifdef FRT_CHECK
        if (n > 0 && (x.lo < lo[k] || x.lo >= lo[k] + ext[k] || x.lo + (n - 1) * x.st < lo[k] || x.lo + (n - 1) * x.st >= lo[k] + ext[k])) throw std::runtime_error("frt: section out of bounds");
#endif
        if (n > 0) off += long(x.lo - lo[k]) * str[k];
        r.lo[m] = 1;
        r.ext[m] = n;
        r.str[m] = str[k] * x.st;
        ++m;
      }
      ++k;
    };
    (one(s), ...);
    r.p = (r.size() > 0 || M == 0) ? p + off : p;
    return r;
  }
};

template <class T, int N>
struct Fal : Fa<T, N> {
  std::vector<T> store;
  Fal() = default;
  Fal(const Fal& o) : Fa<T, N>(o), store(o.store) { if (!store.empty()) this->p = store.data(); }
  Fal& operator=(const Fal& o) {
    if (this == &o) return *this;
    static_cast<Fa<T, N>&>(*this) = o;
    store = o.store;
    if (!store.empty()) this->p = store.data();
    return *this;
  }
  template <class... B>
  void allocate(B... b) {
    static_assert(sizeof...(B) == 2 * N);
    int bb[2 * N] = {int(b)...};
    long s = 1;
    for (int k = 0; k < N; ++k) {
      this->lo[k] = bb[2 * k];
      this->ext[k] = std::max(0, bb[2 * k + 1] - bb[2 * k] + 1);
      this->str[k] = s;
      s *= this->ext[k];
    }
    store.assign(std::size_t(s), frt_uninit<T>());
    this->p = store.data();
    if (s == 0) this->p = reinterpret_cast<T*>(&store);  // allocated but empty
  }
  void deallocate() {
    store.clear();
    store.shrink_to_fit();
    this->p = nullptr;
    for (int k = 0; k < N; ++k) { this->ext[k] = 0; this->lo[k] = 1; }
  }
  // pointer assignment: this becomes a view of o (no ownership)
  void point(const Fa<T, N>& o) {
    store.clear();
    static_cast<Fa<T, N>&>(*this) = o;
  }
};

// A contiguous copy of a non-contiguous section, for an explicit-shape / assumed-size dummy argument: Fortran copies the section in
// before the call and back out after it (unless the dummy is intent(in)). The copy lives to the end of the call's full-expression.
template <class T, int N>
struct Packed {
  Fa<T, N> src;
  std::vector<T> buf;
  bool out;
  Packed(const Fa<T, N>& s, bool copy_out) : src(s), buf(std::size_t(s.size())), out(copy_out) {
    each([&](long k, long off) { buf[std::size_t(k)] = src.p[off]; });
  }
  Packed(const Packed&) = delete;
  Packed& operator=(const Packed&) = delete;
  ~Packed() {
    if (out) each([&](long k, long off) { src.p[off] = buf[std::size_t(k)]; });
  }
  T* ptr() { return buf.empty() ? src.p : buf.data(); }
  template <class F>
  void each(F f) const {
    long n = src.size();
    int ii[N > 0 ? N : 1] = {};
    for (long k = 0; k < n; ++k) {
      long off = 0;
      for (int d = 0; d < N; ++d) off += long(ii[d]) * src.str[d];
      f(k, off);
      for (int d = 0; d < N; ++d) {
        if (++ii[d] < src.ext[d]) break;
        ii[d] = 0;
      }
    }
  }
};
template <class T, int N>
inline Packed<T, N> frt_pack(const Fa<T, N>& s, bool copy_out) { return Packed<T, N>(s, copy_out); }

// an array with its own storage, filled with `init` (default member initialiser of a fixed-size component)
template <class T, int N, class... B>
inline Fal<T, N> fal_make(T init, B... b) {
  Fal<T, N> r;
  r.allocate(b...);
  for (auto& x : r.store) x = init;
  return r;
}

// address of a temporary, for an expression passed to an optional scalar dummy argument
template <class T>
inline std::remove_cvref_t<T>* tmpaddr(T&& v) { return const_cast<std::remove_cvref_t<T>*>(&v); }

// a view of an array (never a copy of an allocatable's storage)
template <class T, int N>
inline Fa<T, N> fview(const Fa<T, N>& a) { return a; }

// whole-array (contiguous) element access helpers
template <class T, int N>
inline T* fptr(const Fa<T, N>& a) { return a.p; }

// Fortran intrinsics on arrays
template <class T, int N>
inline int fsize(const Fa<T, N>& a) { return int(a.size()); }
template <class T, int N>
inline int fsize(const Fa<T, N>& a, int d) { return a.ext[d - 1]; }

}  // namespace lfric::physics
