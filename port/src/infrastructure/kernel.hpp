// What a kernel author includes: everything a kernel sees, and nothing of the
// PSy layer that runs it.
//
//   #include "infrastructure/kernel.hpp"
//
//   struct my_kernel {
//     static constexpr const char* name = "my";
//     static constexpr auto meta_args = psy::args(psy::field(GH_REAL, GH_INC, W2), psy::field(GH_REAL, GH_READ, W3));
//     static constexpr auto operates_on = CELL_COLUMN;
//     LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& a, const psy::in<>& b) const {
//       for (int k = 0; k < col.nlayers; ++k) a(0, k) = psy::min(a(0, k), b(0, k));
//     }
//   };
//
// The metadata vocabulary (kernel_metadata.hpp) comes with it. The accessors
// below are what psy::invoke (invoke.hpp) hands the kernel for each metadata
// entry: a(df, k) is the value of dof df at layer k of the column, so no
// dofmap reaches kernel code.
#pragma once

#include <Kokkos_Core.hpp>

#include "infrastructure/constants.hpp"
#include "infrastructure/kernel_metadata.hpp"

// Marks a kernel's operator(): callable on the device as well as the host.
#define LFRIC_KERNEL KOKKOS_INLINE_FUNCTION

namespace lfric::psy {

// The maths kernels use, under plain names, so kernel text does not mention Kokkos.
using Kokkos::abs;
using Kokkos::max;
using Kokkos::min;
using Kokkos::sqrt;

// ============================================================================
// What a kernel sees: one column
// ============================================================================

struct Column {
  int cell;     // zero-based cell index (the Fortran's cell - 1)
  int nlayers;  // layers of the space the kernel updates
};

// A field on one column. a(df, k) is the value of dof df at layer k;
// index(df) the position of its bottom-layer value in the field's data.
template <class Real>
struct ColumnField {
  Kokkos::View<Real*> data;
  Kokkos::View<const int**> map;
  int cell;
  KOKKOS_INLINE_FUNCTION Real& operator()(const int df, const int k) const { return data(map(cell, df) + k); }
  KOKKOS_INLINE_FUNCTION int index(const int df) const { return map(cell, df); }
  KOKKOS_INLINE_FUNCTION int ndf() const { return static_cast<int>(map.extent(1)); }
};

// GH_FIELD*N: a(i, df, k) is component i.
template <class Real, int N>
struct ColumnFieldVector {
  Kokkos::Array<Kokkos::View<Real*>, N> data;
  Kokkos::View<const int**> map;
  int cell;
  KOKKOS_INLINE_FUNCTION Real& operator()(const int i, const int df, const int k) const {
    return data[i](map(cell, df) + k);
  }
  KOKKOS_INLINE_FUNCTION int index(const int df) const { return map(cell, df); }
  KOKKOS_INLINE_FUNCTION int ndf() const { return static_cast<int>(map.extent(1)); }
};

// A field read through a CROSS or REGION stencil. a(s, df, k): stencil cell s
// (0 is the cell itself; for CROSS then W, S, E, N), dof df, layer k.
template <class Real>
struct ColumnStencil {
  Kokkos::View<Real*> data;
  Kokkos::View<const int***> map;
  int cell;
  int size_;
  KOKKOS_INLINE_FUNCTION Real& operator()(const int s, const int df, const int k) const {
    return data(map(cell, s, df) + k);
  }
  KOKKOS_INLINE_FUNCTION int index(const int s, const int df) const { return map(cell, s, df); }
  KOKKOS_INLINE_FUNCTION int size() const { return size_; }
};

// A field read through a CROSS2D stencil. a(branch, i, df, k): branch 0..3
// is W, S, E, N; i = 0 is the cell itself.
template <class Real>
struct ColumnStencil2D {
  Kokkos::View<Real*> data;
  Kokkos::View<const int****> map;
  Kokkos::View<const int**> sizes;
  int cell;
  KOKKOS_INLINE_FUNCTION Real& operator()(const int branch, const int i, const int df, const int k) const {
    return data(map(cell, branch, i, df) + k);
  }
  KOKKOS_INLINE_FUNCTION int index(const int branch, const int i, const int df) const {
    return map(cell, branch, i, df);
  }
  KOKKOS_INLINE_FUNCTION int size(const int branch) const { return sizes(cell, branch); }
};

template <class Real = r_def>
using in = ColumnField<const Real>;  // GH_READ
template <class Real = r_def>
using out = ColumnField<Real>;  // GH_WRITE
template <class Real = r_def>
using inout = ColumnField<Real>;  // GH_INC, GH_READWRITE, GH_READINC: the kernel reads the value it updates
template <int N, class Real = r_def>
using in_vector = ColumnFieldVector<const Real, N>;
template <class Real = r_def>
using in_stencil = ColumnStencil<const Real>;
template <class Real = r_def>
using in_stencil2d = ColumnStencil2D<const Real>;

using Basis = Kokkos::View<const r_def***>;  // (component, df, evaluation point)

}  // namespace lfric::psy
