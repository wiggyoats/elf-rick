// The work arrays of a kernel that are as long as a column (the Fortran's automatic arrays, `real :: x(0:nlayers)`).
//
// On the CPU they are by default ordinary local arrays of a fixed length, max_column_layers (constants.hpp). On a CUDA device a local
// array lives in the thread's local memory, which the CUDA runtime reserves for every resident thread at the size of the
// largest kernel, so a long limit costs gigabytes in every process and a short one refuses tall columns.
//
// With LFRIC_DYNAMIC_COLUMN_SCRATCH (a configure option, on by default in a CUDA build) their length follows the column at run time and
// their memory is one device buffer per process (column_pool.hpp): a loop is launched in batches of as many cells as the
// buffer has room for, and a cell's slice is picked by its position in the batch, so no thread index is needed and
// memory is used for the columns of a batch, not for every thread the card could hold. Loops that run on the host, and
// every loop of a CPU build with the option (a way to check this code without a GPU), take a per-thread host buffer.
//
// In a kernel (or a function it calls, which is then given the Column):
//
//   static constexpr std::size_t column_scratch_bytes(const int levels) {  // everything held at one time
//     return lfric::column_array_bytes<r_def>(levels) + lfric::column_array_bytes<int>(levels);
//   }
//   ...
//     LFRIC_COLUMN_SCRATCH(col);                    // in the scope that declares the arrays; defines column_levels
//     LFRIC_COLUMN_ARRAY(r_def, x, column_levels);  // r_def x[column_levels]
//     LFRIC_COLUMN_ARRAY2(r_def, f, column_levels, 5);  // r_def f[column_levels][5]
//
// column_levels is max_column_layers without the option, and with it the column's own layers plus column_level_margin. The
// arrays are given back at the end of the scope of LFRIC_COLUMN_SCRATCH. They start with undefined values either way.
// A kernel that asks for more than its column_scratch_bytes, or that declares none, stops the run with a message; with
// LFRIC_COLUMN_SCRATCH_CHECK every index is checked as well.
// lfric_apps tools/check_column_scratch.py (ctest lint_column_scratch) compares the two in the source, without a device run.
#pragma once

#include <Kokkos_Core.hpp>

#include <cstddef>

#include "infrastructure/constants.hpp"

#ifdef LFRIC_DYNAMIC_COLUMN_SCRATCH
#include <vector>
#endif

namespace lfric {

// Slices and arrays start on 16-byte boundaries.
constexpr std::size_t column_scratch_round(const std::size_t bytes) { return (bytes + 15) & ~std::size_t(15); }

// What an array of n values of T takes, for a kernel's column_scratch_bytes.
template <class T>
constexpr std::size_t column_array_bytes(const int n) {
  return column_scratch_round(static_cast<std::size_t>(n) * sizeof(T));
}

#ifndef LFRIC_DYNAMIC_COLUMN_SCRATCH

#define LFRIC_COLUMN_SCRATCH(col) [[maybe_unused]] constexpr int column_levels = lfric::max_column_layers
#define LFRIC_COLUMN_ARRAY(T, name, n) T name[n]
#define LFRIC_COLUMN_ARRAY2(T, name, n1, n2) T name[n1][n2]
// An object holding column arrays: Type(ColumnStack&, int levels) with the option, default-constructed without.
#define LFRIC_COLUMN_OBJECT(Type, name) Type name

#else

// The most any kernel's arrays need beyond the number of layers is 5 (polyv_w3_koren: two extra values at each end, and
// one for one-based indices).
inline constexpr int column_level_margin = 8;
KOKKOS_INLINE_FUNCTION constexpr int column_levels_of(const int nlayers) { return nlayers + column_level_margin; }

// One column's slice, carried by psy::Column. `used` moves as arrays are taken and given back.
struct ColumnScratch {
  mutable char* base = nullptr;
  mutable std::size_t size = 0;
  mutable std::size_t used = 0;
};

// The calling host thread's buffer, at least `bytes` long. One column is computed at a time on a thread.
inline ColumnScratch host_column_scratch(const std::size_t bytes) {
  thread_local std::vector<std::max_align_t> buffer;
  const std::size_t n = bytes / sizeof(std::max_align_t) + 1;
  if (buffer.size() < n) buffer.resize(n);
  return {reinterpret_cast<char*>(buffer.data()), bytes, 0};
}
// For a kernel called directly on the host with a bare Column{cell, nlayers} (the unit tests), whose needs are not known here:
// more than twice what the largest kernel takes.
inline void attach_host_column_scratch(const ColumnScratch& s, const int levels) {
  const ColumnScratch h = host_column_scratch(static_cast<std::size_t>(levels) * 512 + 16384);
  s.base = h.base;
  s.size = h.size;
}

template <class T>
struct ColumnArray {
  T* p;
  int n;
  KOKKOS_INLINE_FUNCTION operator T*() const { return p; }
  template <class I>
  KOKKOS_INLINE_FUNCTION T& operator[](const I i) const {
#ifdef LFRIC_COLUMN_SCRATCH_CHECK
    if (i < 0 || i >= n) Kokkos::abort("column scratch: index outside a column array");
#endif
    return p[i];
  }
};
template <class T>
struct ColumnArray2 {  // a[i][j], j fastest
  T* p;
  int n1, n2;
  KOKKOS_INLINE_FUNCTION ColumnArray<T> operator[](const int i) const {
#ifdef LFRIC_COLUMN_SCRATCH_CHECK
    if (i < 0 || i >= n1) Kokkos::abort("column scratch: index outside a column array");
#endif
    return {p + static_cast<std::size_t>(i) * n2, n2};
  }
};

// Takes arrays from the column's slice and gives them back when it goes out of scope.
class ColumnStack {
 public:
  KOKKOS_INLINE_FUNCTION ColumnStack(const ColumnScratch& s, [[maybe_unused]] const int levels) : s_(s), mark_(s.used) {
    if (s.base == nullptr) {
      KOKKOS_IF_ON_HOST((attach_host_column_scratch(s, levels);))
      KOKKOS_IF_ON_DEVICE((Kokkos::abort("column scratch: the kernel declares no column_scratch_bytes");))
    }
  }
  KOKKOS_INLINE_FUNCTION ~ColumnStack() { s_.used = mark_; }
  ColumnStack(const ColumnStack&) = delete;
  ColumnStack& operator=(const ColumnStack&) = delete;

  template <class T>
  KOKKOS_INLINE_FUNCTION ColumnArray<T> take(const int n) const {
    const std::size_t bytes = column_array_bytes<T>(n);
    if (n < 0 || bytes > s_.size - s_.used) Kokkos::abort("column scratch: the kernel takes more than its column_scratch_bytes");
    T* p = reinterpret_cast<T*>(s_.base + s_.used);
    s_.used += bytes;
    return {p, n};
  }
  template <class T>
  KOKKOS_INLINE_FUNCTION ColumnArray2<T> take2(const int n1, const int n2) const {
    return {take<T>(n1 * n2).p, n1, n2};
  }

 private:
  const ColumnScratch& s_;
  std::size_t mark_;
};

#define LFRIC_COLUMN_SCRATCH(col)                                       \
  [[maybe_unused]] const int column_levels = lfric::column_levels_of((col).nlayers); \
  const lfric::ColumnStack column_stack((col).scratch, column_levels)
#define LFRIC_COLUMN_ARRAY(T, name, n) const auto name = column_stack.template take<T>(n)
#define LFRIC_COLUMN_ARRAY2(T, name, n1, n2) const auto name = column_stack.template take2<T>(n1, n2)
#define LFRIC_COLUMN_OBJECT(Type, name) Type name(column_stack, column_levels)

#endif

}  // namespace lfric
