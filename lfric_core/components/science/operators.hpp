// Algorithm-level operations on assembled operators and fields. Each function
// stands for one kernel call inside a PSyclone invoke(): the kernel is a
// functor in components/science/fem_kernels.hpp and psy::invoke supplies the loop bounds,
// colouring, halo exchanges and dirty marks PSyclone generates for it:
//   * kernels that add into dofs shared between cells loop over owned cells
//     and the depth-1 halo, after bringing the fields they read up to date
//     there, and run coloured when threaded;
//   * kernels that write cell-local data (operators, discontinuous fields)
//     loop over owned cells or, for operators, the depth-1 halo as well.
#pragma once

#include <Kokkos_Core.hpp>

#include <array>
#include <string>

#include "components/driver/coordinates.hpp"
#include "infrastructure/field.hpp"
#include "infrastructure/invoke.hpp"
#include "infrastructure/operator.hpp"
#include "infrastructure/psy.hpp"
#include "infrastructure/quadrature.hpp"
#include "components/science/fem_kernels.hpp"

namespace lfric::ops {

template <class Real>
void exchange_if_dirty(const FieldT<Real>& f) {
  if (f.is_dirty(1)) f.halo_exchange(1);
}

// The mesh geometry in the form kernels take it.
inline kernels::Geometry make_geometry(const Coordinates& c) {
  for (const Field& chi : c.chi) exchange_if_dirty(chi);
  exchange_if_dirty(c.panel_id);
  kernels::Geometry g;
  g.chi1 = c.chi[0].data();
  g.chi2 = c.chi[1].data();
  g.chi3 = c.chi[2].data();
  g.panel_id = c.panel_id.data();
  g.map_chi = c.chi[0].fs().dofmap();
  g.map_pid = c.panel_id.fs().dofmap();
  g.ndf_chi = c.chi[0].fs().ndf();
  g.transform = c.transform;
  if (g.ndf_chi > kernels::max_ndf_chi) throw std::runtime_error("Coordinate space order is too high for the kernels");
  return g;
}

inline lfric::View<const int**> boundary_values(const FunctionSpace& fs) {
  lfric::View<int**> bv("dof_on_vert_boundary", fs.ndf(), 2);
  auto host = Kokkos::create_mirror_view(bv);
  for (int df = 0; df < fs.ndf(); ++df)
    for (int side = 0; side < 2; ++side) host(df, side) = fs.dof_on_vert_boundary(df, side);
  Kokkos::deep_copy(bv, host);
  return bv;
}

// --- building operators -------------------------------------------------------

// The mesh kernels take chi on a space the geometry code has room for. (The
// coordinate fields' halos are brought up to date by psy::invoke, which reads
// chi and panel_id to depth 1 in an operator loop.)
inline void check_coordinates(const Coordinates& c) {
  if (c.chi[0].fs().ndf() > kernels::max_ndf_chi) throw std::runtime_error("Coordinate space order is too high for the kernels");
}

// Mass matrix of a vector (W2-like) space.
inline void compute_mass_matrix_w2(const Operator& mm, const Coordinates& c, const kernels::QuadratureViews& q) {
  check_coordinates(c);
  if (mm.fs_from().ndf() > kernels::max_ndf_vector || q.nqp_h * q.nqp_v > kernels::max_nqp)
    throw std::runtime_error("compute_mass_matrix_w2: space or quadrature too large for the kernel");
  psy::invoke(kernels::compute_mass_matrix_w2_kernel{c.transform}, mm, c.chi, c.panel_id, q);
}

// Mass matrix of W1.
inline void compute_mass_matrix_w1(const Operator& mm, const Coordinates& c, const kernels::QuadratureViews& q) {
  check_coordinates(c);
  if (mm.fs_from().ndf() > kernels::max_ndf_w1 || q.nqp_h * q.nqp_v > kernels::max_nqp)
    throw std::runtime_error("compute_mass_matrix_w1: space or quadrature too large for the kernel");
  psy::invoke(kernels::compute_mass_matrix_w1_kernel{c.transform}, mm, c.chi, c.panel_id, q);
}

// Weak curl operator from W1 to W2.
inline void compute_curl_operator(const Operator& curl, const Coordinates& c, const kernels::QuadratureViews& q) {
  check_coordinates(c);
  if (curl.fs_from().ndf() > kernels::max_ndf_w1 || q.nqp_h * q.nqp_v > kernels::max_nqp)
    throw std::runtime_error("compute_curl_operator: space or quadrature too large for the kernel");
  psy::invoke(kernels::compute_curl_operator_kernel{c.transform}, curl, c.chi, c.panel_id, q);
}

// Mass matrix of a scalar space (W3, Wtheta).
template <class Real>
void compute_mass_matrix_w_scalar(const OperatorT<Real>& mm, const Coordinates& c, const kernels::QuadratureViews& q,
                                  const bool extended_mesh = false) {
  check_coordinates(c);
  if (mm.fs_from().ndf() > kernels::max_ndf_local || q.nqp_h * q.nqp_v > kernels::max_nqp)
    throw std::runtime_error("compute_mass_matrix_w_scalar: space or quadrature too large for the kernel");
  psy::invoke(kernels::compute_mass_matrix_w_scalar_kernel<Real>{c.transform}, mm, c.chi, c.panel_id, extended_mesh, q);
}

// Divergence operator from a W2-like space to W3 (rehabilitated form only).
inline void compute_div_operator(const Operator& div, const Coordinates& c, const kernels::QuadratureViews& q) {
  // The kernel's metadata names W2; the Fortran algorithms also call it with W2H and W2V operators.
  if (div.fs_from().kind() == FsKind::W2)
    psy::invoke(kernels::compute_div_operator_kernel{}, div, c.chi, c.panel_id, q);
  else
    psy::invoke(kernels::compute_div_operator_w2_family_kernel{}, div, c.chi, c.panel_id, q);
}

// inverse = each cell's matrix inverted.
inline void invert_local_operator(const Operator& inverse, const Operator& op) {
  if (op.fs_to().ndf() > kernels::max_ndf_local) throw std::runtime_error("invert_local_operator: matrix too large");
  psy::invoke(kernels::invert_local_operator_kernel{}, inverse, op);
}

// The functions below work in whichever precision their arguments hold; all
// arguments to one call must share it.

// xy = x y, cell by cell.
template <class Real>
void operator_x_times_y(const OperatorT<Real>& xy, const OperatorT<Real>& x, const OperatorT<Real>& y) {
  psy::invoke(kernels::operator_x_times_y_kernel<Real>{}, xy, x, y);
}

// --- applying operators -------------------------------------------------------

// lhs += op x, where lhs has dofs shared between cells.
template <class Real>
void matrix_vector(const FieldT<Real>& lhs, const FieldT<Real>& x, const OperatorT<Real>& op) {
  psy::invoke(kernels::matrix_vector_kernel<Real>{}, lhs, x, op);
}

// lhs += op^T x, where op maps lhs's space to x's space.
template <class Real>
void transpose_matrix_vector(const FieldT<Real>& lhs, const FieldT<Real>& x, const OperatorT<Real>& op) {
  if (lhs.fs().ndf() > kernels::max_ndf_w1) throw std::runtime_error("transpose_matrix_vector: space too large");
  psy::invoke(kernels::transpose_matrix_vector_kernel<Real>{}, lhs, x, op);
}

// lhs = op x, where lhs is discontinuous between cells.
template <class Real>
void dg_matrix_vector(const FieldT<Real>& lhs, const FieldT<Real>& x, const OperatorT<Real>& op) {
  psy::invoke(kernels::dg_matrix_vector_kernel<Real>{}, lhs, x, op);
}

// Zeroes the field on the bottom and top boundaries of the domain.
template <class Real>
void enforce_bc(const FieldT<Real>& field) {
  psy::invoke(kernels::enforce_bc_kernel<Real>{}, field);
}

// field += the diagonal of op, cell by cell.
template <class Real>
void mm_diagonal(const FieldT<Real>& field, const OperatorT<Real>& op) {
  psy::invoke(kernels::mm_diagonal_kernel<Real>{}, field, op);
}

}  // namespace lfric::ops
