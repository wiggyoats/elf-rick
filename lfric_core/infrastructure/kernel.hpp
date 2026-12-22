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

#include <type_traits>

#include "infrastructure/column_scratch.hpp"
#include "infrastructure/constants.hpp"
#include "support/device_libm.hpp"
#include "infrastructure/kernel_metadata.hpp"

// Marks a kernel's operator(): callable on the device as well as the host.
#define LFRIC_KERNEL KOKKOS_INLINE_FUNCTION

namespace lfric::psy {

// The maths kernels use, under plain names, so kernel text does not mention Kokkos.
using Kokkos::abs;
using lfric::dlibm::acos;
using lfric::dlibm::asin;
using lfric::dlibm::atan;
using lfric::dlibm::atan2;
using Kokkos::copysign;
using lfric::dlibm::cos;
using lfric::dlibm::exp;
using Kokkos::fmax;
using Kokkos::fmin;
using lfric::dlibm::log;
using lfric::dlibm::log10;
using Kokkos::max;
using Kokkos::min;
using lfric::dlibm::pow;
using Kokkos::signbit;
using lfric::dlibm::sin;
using Kokkos::sqrt;
using lfric::dlibm::tan;

// ============================================================================
// What a kernel sees: one column
// ============================================================================

struct Column {
  int cell;     // zero-based cell index (the Fortran's cell - 1)
  int nlayers;  // layers of the space the kernel updates
#ifdef LFRIC_DYNAMIC_COLUMN_SCRATCH
  ColumnScratch scratch{};  // memory for the kernel's column arrays (column_scratch.hpp)
#endif
};

// GH_SCALAR_ARRAY (rank 1, GH_READ): a(i) is the i-th value, counted from 0 (the Fortran counts from 1); size() is the
// extent the Fortran passes as its own argument.
template <class T>
struct ScalarArray {
  lfric::View<const T*> data;
  KOKKOS_INLINE_FUNCTION const T& operator()(const int i) const { return data(i); }
  KOKKOS_INLINE_FUNCTION int size() const { return static_cast<int>(data.extent(0)); }
};

// A field on one column. a(df, k) is the value of dof df at layer k;
// index(df) the position of its bottom-layer value in the field's data.
template <class Real>
struct ColumnField {
  lfric::View<Real*> data;
  lfric::View<const int**> map;
  int cell;
  KOKKOS_INLINE_FUNCTION Real& operator()(const int df, const int k) const { return data(map(cell, df) + k); }
  KOKKOS_INLINE_FUNCTION int index(const int df) const { return map(cell, df); }
  KOKKOS_INLINE_FUNCTION int ndf() const { return static_cast<int>(map.extent(1)); }
  // Dof i of the whole field, counted from the first dof and not through this
  // column's dofmap: for a kernel the Fortran gives the whole array and that
  // reads it at a fixed position (panel_id(1) in the scalar mass matrix).
  KOKKOS_INLINE_FUNCTION Real& dof(const int i) const { return data(i); }
};

// GH_FIELD*N: a(i, df, k) is component i.
template <class Real, int N>
struct ColumnFieldVector {
  Kokkos::Array<lfric::View<Real*>, N> data;
  lfric::View<const int**> map;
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
  lfric::View<Real*> data;
  lfric::View<const int***> map;
  int cell;
  int size_;
  KOKKOS_INLINE_FUNCTION Real& operator()(const int s, const int df, const int k) const {
    return data(map(cell, s, df) + k);
  }
  KOKKOS_INLINE_FUNCTION int index(const int s, const int df) const { return map(cell, s, df); }
  KOKKOS_INLINE_FUNCTION int size() const { return size_; }
  KOKKOS_INLINE_FUNCTION int ndf() const { return static_cast<int>(map.extent(2)); }
};

// GH_FIELD*N read through a CROSS or REGION stencil: a(c, s, df, k) is component c. The components share the
// stencil's dofmap.
template <class Real, int N>
struct ColumnStencilVector {
  Kokkos::Array<lfric::View<Real*>, N> data;
  lfric::View<const int***> map;
  int cell;
  int size_;
  KOKKOS_INLINE_FUNCTION Real& operator()(const int c, const int s, const int df, const int k) const {
    return data[c](map(cell, s, df) + k);
  }
  KOKKOS_INLINE_FUNCTION int index(const int s, const int df) const { return map(cell, s, df); }
  KOKKOS_INLINE_FUNCTION int size() const { return size_; }
  KOKKOS_INLINE_FUNCTION int ndf() const { return static_cast<int>(map.extent(2)); }
};

// A field read through a CROSS2D stencil. a(branch, i, df, k): branch 0..3
// is W, S, E, N; i = 0 is the cell itself.
template <class Real>
struct ColumnStencil2D {
  lfric::View<Real*> data;
  lfric::View<const int****> map;
  lfric::View<const int**> sizes;
  int cell;
  KOKKOS_INLINE_FUNCTION Real& operator()(const int branch, const int i, const int df, const int k) const {
    return data(map(cell, branch, i, df) + k);
  }
  KOKKOS_INLINE_FUNCTION int index(const int branch, const int i, const int df) const {
    return map(cell, branch, i, df);
  }
  KOKKOS_INLINE_FUNCTION int size(const int branch) const { return sizes(cell, branch); }
};

// GH_FIELD*N read through a CROSS2D stencil: a(c, branch, i, df, k) is component c. The components share the
// stencil's dofmap.
template <class Real, int N>
struct ColumnStencil2DVector {
  Kokkos::Array<lfric::View<Real*>, N> data;
  lfric::View<const int****> map;
  lfric::View<const int**> sizes;
  int cell;
  KOKKOS_INLINE_FUNCTION Real& operator()(const int c, const int branch, const int i, const int df,
                                          const int k) const {
    return data[c](map(cell, branch, i, df) + k);
  }
  KOKKOS_INLINE_FUNCTION int index(const int branch, const int i, const int df) const {
    return map(cell, branch, i, df);
  }
  KOKKOS_INLINE_FUNCTION int size(const int branch) const { return sizes(cell, branch); }
};

// A field on the other mesh of an inter-grid kernel (mesh_arg = GH_FINE): the whole field, addressed by the fine
// cells of the cell map. a(fine_cell, df, k) is dof df of layer k of that cell.
template <class Real>
struct WholeField {
  lfric::View<Real*> data;
  lfric::View<const int**> map;
  KOKKOS_INLINE_FUNCTION Real& operator()(const int fine_cell, const int df, const int k) const {
    return data(map(fine_cell, df) + k);
  }
  KOKKOS_INLINE_FUNCTION int ndf() const { return static_cast<int>(map.extent(1)); }
};

// What an inter-grid kernel is given first (the Fortran's cell_map(:,:,cell), ncell_fine_per_coarse_x / _y and
// ncell_fine): cell_map(x, y) is the fine cell at (x, y) under the coarse cell.
struct CellMap {
  lfric::View<const int***> map;
  int cell;
  int ncpc_x_, ncpc_y_, ncell_fine_;
  KOKKOS_INLINE_FUNCTION int operator()(const int x, const int y) const { return map(cell, x, y); }
  KOKKOS_INLINE_FUNCTION int ncpc_x() const { return ncpc_x_; }
  KOKKOS_INLINE_FUNCTION int ncpc_y() const { return ncpc_y_; }
  KOKKOS_INLINE_FUNCTION int ncell_fine() const { return ncell_fine_; }
};

template <class Real = r_def>
using in_fine = WholeField<const Real>;  // GH_READ, mesh_arg = GH_FINE
template <class Real = r_def>
using inout_fine = WholeField<Real>;  // GH_READWRITE, mesh_arg = GH_FINE

template <class Real = r_def>
using in = ColumnField<const Real>;  // GH_READ
template <class Real = r_def>
using out = ColumnField<Real>;  // GH_WRITE
template <class Real = r_def>
using inout = ColumnField<Real>;  // GH_INC, GH_READWRITE, GH_READINC: the kernel reads the value it updates
template <int N, class Real = r_def>
using in_vector = ColumnFieldVector<const Real, N>;
template <int N, class Real = r_def>
using out_vector = ColumnFieldVector<Real, N>;  // GH_WRITE
template <int N, class Real = r_def>
using inout_vector = ColumnFieldVector<Real, N>;  // GH_INC, GH_READWRITE, GH_READINC
template <class Real = r_def>
using in_stencil = ColumnStencil<const Real>;
template <class Real = r_def>
using in_stencil2d = ColumnStencil2D<const Real>;
template <int N, class Real = r_def>
using in_stencil2d_vector = ColumnStencil2DVector<const Real, N>;
template <int N, class Real = r_def>
using in_stencil_vector = ColumnStencilVector<const Real, N>;

// An LMA operator (GH_OPERATOR) on one column: a(k, df_to, df_from) is the entry
// of layer k's local matrix, mapping the dofs of the "from" space to those of
// the "to" space; ndf_to() / ndf_from() are the Fortran's ndf for each.
template <class Real>
struct ColumnOperator {
  lfric::View<Real***> data;
  int cell;
  int nlayers;
  KOKKOS_INLINE_FUNCTION Real& operator()(const int k, const int df_to, const int df_from) const {
    return data(cell * nlayers + k, df_to, df_from);
  }
  // The entry of another cell's column: the Fortran's whole local_stencil read at stencil_ik, for the kernels of
  // psykal_lite_mod that read operators at the cells of a LITE_CELL_STENCIL.
  KOKKOS_INLINE_FUNCTION Real& at_cell(const int other_cell, const int k, const int df_to, const int df_from) const {
    return data(other_cell * nlayers + k, df_to, df_from);
  }
  KOKKOS_INLINE_FUNCTION int ndf_to() const { return static_cast<int>(data.extent(1)); }
  KOKKOS_INLINE_FUNCTION int ndf_from() const { return static_cast<int>(data.extent(2)); }
};

template <class Real = r_def>
using in_operator = ColumnOperator<const Real>;  // GH_READ
template <class Real = r_def>
using out_operator = ColumnOperator<Real>;  // GH_WRITE
template <class Real = r_def>
using inout_operator = ColumnOperator<Real>;  // GH_READWRITE

using Basis = lfric::View<const r_def***>;  // (component, df, evaluation point)

// What a GH_QUADRATURE_XYoZ kernel receives after its basis functions (the
// Fortran's nqp_h, nqp_v, wqp_h, wqp_v): the number of horizontal and vertical
// points and their weights. Basis arrays are indexed (component, df, point)
// with point = qp_h + qp_v * nqp_h, horizontal points fastest.
struct Quadrature {
  int nqp_h = 0, nqp_v = 0;
  lfric::View<const r_def*> wqp_h, wqp_v;
};

// Basis functions at the points of a face or edge quadrature rule: (component, df, point, face or edge).
using FaceBasis = lfric::View<const r_def****>;

// What a GH_QUADRATURE_FACE kernel receives after its basis functions (the Fortran's nfaces_qr, nqp_f, wqp_f): the
// number of faces of the rule, the points on each, and the weights (point, face).
struct FaceQuadrature {
  int nfaces = 0, nqp_f = 0;
  lfric::View<const r_def**> wqp_f;
};

// The same for GH_QUADRATURE_EDGE (nedges_qr, nqp_e, wqp_e).
struct EdgeQuadrature {
  int nedges = 0, nqp_e = 0;
  lfric::View<const r_def**> wqp_e;
};

// A reference-element property that is a set of vectors: (component, face), the Fortran's
// outward_normals_to_horizontal_faces(:, face) and its siblings.
using ReferenceNormals = lfric::View<const r_def**>;

// meta_mesh adjacent_face, for one cell: a(face) is the face of the neighbouring cell that the cell's horizontal face
// `face` is, zero-based.
struct AdjacentFaces {
  lfric::View<const int**> map;
  int cell;
  KOKKOS_INLINE_FUNCTION int operator()(const int face) const { return map(cell, face); }
};

// A column-assembled operator (GH_COLUMNWISE_OPERATOR) on one column: the Fortran's columnwise_matrix(:, :, cell)
// with nrow, ncol, bandwidth, alpha, beta, gamma_m and gamma_p. a(i, b) is band entry b (zero-based) of row i
// (zero-based: the Fortran's row i + 1); j_minus / j_plus take and give one-based rows and columns, as the
// Fortran's band limits. The column-banded dofmaps (assembly kernels) and indirection dofmaps (apply kernels) that
// PSyclone passes after the arguments are carried here.
template <class Real>
struct ColumnColumnwiseOperator {
  using R = std::remove_const_t<Real>;
  lfric::View<Real***> matrix;  // (cell, row, band)
  int cell;
  int nrow, ncol, bandwidth, alpha, beta, gamma_m, gamma_p;
  lfric::View<const int**> banded_to, banded_from;           // (df, layer): one-based row / column
  lfric::View<const int*> indirection_to, indirection_from;  // (row - 1): one-based offset from the column's dof 0
  KOKKOS_INLINE_FUNCTION Real& operator()(const int i, const int b) const { return matrix(cell, i, b); }
  KOKKOS_INLINE_FUNCTION int j_minus(const int i) const {
    return static_cast<int>(Kokkos::ceil(static_cast<R>(alpha * i - gamma_p) / (R(1) * beta)));
  }
  KOKKOS_INLINE_FUNCTION int j_plus(const int i) const {
    return static_cast<int>(Kokkos::floor(static_cast<R>(alpha * i + gamma_m) / (R(1) * beta)));
  }
};

template <class Real = r_solver>
using in_columnwise_operator = ColumnColumnwiseOperator<const Real>;  // GH_READ
template <class Real = r_solver>
using out_columnwise_operator = ColumnColumnwiseOperator<Real>;  // GH_WRITE, GH_READWRITE

// LITE_CELL_STENCIL for one cell: a(e) is the e-th cell of psykal_lite's cell_stencil (0 the cell itself, then the
// neighbours that exist, W, S, E, N, packed to the front), -1 past them; size() is the Fortran's stencil_size.
struct LiteCellStencil {
  lfric::View<const int**> map;
  int cell;
  KOKKOS_INLINE_FUNCTION int operator()(const int e) const { return map(cell, e); }
  KOKKOS_INLINE_FUNCTION int size() const { return static_cast<int>(map.extent(1)); }
};

// What the boundary-condition kernel (enforce_bc) receives, as PSyclone passes
// boundary_dofs: (df, side) is 0 where dof df lies on the bottom (side 0) or
// top (side 1) boundary of the domain and 1 elsewhere.
using BoundaryDofs = lfric::View<const int**>;

}  // namespace lfric::psy
