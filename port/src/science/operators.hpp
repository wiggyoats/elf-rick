// Algorithm-level operations on assembled operators and fields. Each function
// stands for one kernel call inside a PSyclone invoke(), and carries the loop
// bounds and halo handling PSyclone generates for it:
//   * kernels that add into dofs shared between cells loop over owned cells
//     and the depth-1 halo, after bringing the fields they read up to date
//     there, and run coloured when threaded;
//   * kernels that write cell-local data (operators, discontinuous fields)
//     loop over owned cells or, for operators, the depth-1 halo as well.
#pragma once

#include <Kokkos_Core.hpp>

#include <array>
#include <string>

#include "driver/coordinates.hpp"
#include "infrastructure/field.hpp"
#include "infrastructure/operator.hpp"
#include "infrastructure/psy.hpp"
#include "infrastructure/quadrature.hpp"
#include "science/fem_kernels.hpp"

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

inline Kokkos::View<const int**> boundary_values(const FunctionSpace& fs) {
  Kokkos::View<int**> bv("dof_on_vert_boundary", fs.ndf(), 2);
  auto host = Kokkos::create_mirror_view(bv);
  for (int df = 0; df < fs.ndf(); ++df)
    for (int side = 0; side < 2; ++side) host(df, side) = fs.dof_on_vert_boundary(df, side);
  Kokkos::deep_copy(bv, host);
  return bv;
}

// --- building operators -------------------------------------------------------

// Mass matrix of a vector (W2-like) space.
inline void compute_mass_matrix_w2(const Operator& mm, const Coordinates& c, const kernels::QuadratureViews& q) {
  const auto g = make_geometry(c);
  const FunctionSpace& fs = mm.fs_from();
  if (fs.ndf() > kernels::max_ndf_vector || q.nqp_h * q.nqp_v > kernels::max_nqp)
    throw std::runtime_error("compute_mass_matrix_w2: space or quadrature too large for the kernel");
  const kernels::Basis basis = fs.basis_at(q.points, false);
  const kernels::Basis basis_chi = c.chi[0].fs().basis_at(q.points, false);
  const kernels::Basis diff_basis_chi = c.chi[0].fs().basis_at(q.points, true);
  const auto m = mm.matrix();
  const int nlayers = fs.nlayers(), ndf = fs.ndf(), nqp_h = q.nqp_h, nqp_v = q.nqp_v;
  const auto wh = q.wqp_h, wv = q.wqp_v;
  psy::for_each_cell(
      "compute_mass_matrix_w2", fs.mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        kernels::compute_mass_matrix_w2_code(cell, nlayers, m, g, ndf, basis, basis_chi, diff_basis_chi, nqp_h, nqp_v,
                                             wh, wv);
      });
}

// Mass matrix of W1.
inline void compute_mass_matrix_w1(const Operator& mm, const Coordinates& c, const kernels::QuadratureViews& q) {
  const auto g = make_geometry(c);
  const FunctionSpace& fs = mm.fs_from();
  if (fs.ndf() > kernels::max_ndf_w1 || q.nqp_h * q.nqp_v > kernels::max_nqp)
    throw std::runtime_error("compute_mass_matrix_w1: space or quadrature too large for the kernel");
  const kernels::Basis basis = fs.basis_at(q.points, false);
  const kernels::Basis basis_chi = c.chi[0].fs().basis_at(q.points, false);
  const kernels::Basis diff_basis_chi = c.chi[0].fs().basis_at(q.points, true);
  const auto m = mm.matrix();
  const int nlayers = fs.nlayers(), ndf = fs.ndf(), nqp_h = q.nqp_h, nqp_v = q.nqp_v;
  const auto wh = q.wqp_h, wv = q.wqp_v;
  psy::for_each_cell(
      "compute_mass_matrix_w1", fs.mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        kernels::compute_mass_matrix_w1_code(cell, nlayers, m, g, ndf, basis, basis_chi, diff_basis_chi, nqp_h, nqp_v,
                                             wh, wv);
      });
}

// Weak curl operator from W1 to W2.
inline void compute_curl_operator(const Operator& curl, const Coordinates& c, const kernels::QuadratureViews& q) {
  const auto g = make_geometry(c);
  const FunctionSpace& w2 = curl.fs_to();
  const FunctionSpace& w1 = curl.fs_from();
  if (w1.ndf() > kernels::max_ndf_w1 || q.nqp_h * q.nqp_v > kernels::max_nqp)
    throw std::runtime_error("compute_curl_operator: space or quadrature too large for the kernel");
  const kernels::Basis basis_w2 = w2.basis_at(q.points, false);
  const kernels::Basis diff_basis_w1 = w1.basis_at(q.points, true);
  const kernels::Basis basis_chi = c.chi[0].fs().basis_at(q.points, false);
  const kernels::Basis diff_basis_chi = c.chi[0].fs().basis_at(q.points, true);
  const auto m = curl.matrix();
  const int nlayers = w2.nlayers(), ndf_w2 = w2.ndf(), ndf_w1 = w1.ndf(), nqp_h = q.nqp_h, nqp_v = q.nqp_v;
  const auto wh = q.wqp_h, wv = q.wqp_v;
  psy::for_each_cell(
      "compute_curl_operator", w2.mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        kernels::compute_curl_operator_code(cell, nlayers, m, g, ndf_w2, basis_w2, ndf_w1, diff_basis_w1, basis_chi,
                                            diff_basis_chi, nqp_h, nqp_v, wh, wv);
      });
}

// Mass matrix of a scalar space (W3, Wtheta).
template <class Real>
void compute_mass_matrix_w_scalar(const OperatorT<Real>& mm, const Coordinates& c, const kernels::QuadratureViews& q,
                                  const bool extended_mesh = false) {
  const auto g = make_geometry(c);
  const FunctionSpace& fs = mm.fs_from();
  if (fs.ndf() > kernels::max_ndf_local || q.nqp_h * q.nqp_v > kernels::max_nqp)
    throw std::runtime_error("compute_mass_matrix_w_scalar: space or quadrature too large for the kernel");
  const kernels::Basis basis = fs.basis_at(q.points, false);
  const kernels::Basis basis_chi = c.chi[0].fs().basis_at(q.points, false);
  const kernels::Basis diff_basis_chi = c.chi[0].fs().basis_at(q.points, true);
  const auto m = mm.matrix();
  const int nlayers = fs.nlayers(), ndf = fs.ndf(), nqp_h = q.nqp_h, nqp_v = q.nqp_v;
  const auto wh = q.wqp_h, wv = q.wqp_v;
  psy::for_each_cell(
      "compute_mass_matrix_w_scalar", fs.mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        kernels::compute_mass_matrix_w_scalar_code(cell, nlayers, m, g, extended_mesh, ndf, basis, basis_chi,
                                                   diff_basis_chi, nqp_h, nqp_v, wh, wv);
      });
}

// Divergence operator from a W2-like space to W3 (rehabilitated form only).
inline void compute_div_operator(const Operator& div, const Coordinates& c, const kernels::QuadratureViews& q) {
  make_geometry(c);  // brings the coordinate halos up to date, as the Fortran does
  const FunctionSpace& w3 = div.fs_to();
  const FunctionSpace& w2 = div.fs_from();
  const kernels::Basis basis_w3 = w3.basis_at(q.points, false);
  const kernels::Basis diff_basis_w2 = w2.basis_at(q.points, true);
  const auto m = div.matrix();
  const int nlayers = w3.nlayers(), ndf_w3 = w3.ndf(), ndf_w2 = w2.ndf(), nqp_h = q.nqp_h, nqp_v = q.nqp_v;
  const auto wh = q.wqp_h, wv = q.wqp_v;
  psy::for_each_cell(
      "compute_div_operator", w3.mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        kernels::compute_div_operator_code(cell, nlayers, m, ndf_w3, basis_w3, ndf_w2, diff_basis_w2, nqp_h, nqp_v, wh,
                                           wv);
      });
}

// inverse = each cell's matrix inverted.
inline void invert_local_operator(const Operator& inverse, const Operator& op) {
  const FunctionSpace& fs = op.fs_to();
  if (fs.ndf() > kernels::max_ndf_local) throw std::runtime_error("invert_local_operator: matrix too large");
  const auto mi = inverse.matrix();
  const kernels::ConstMatrix m = op.matrix();
  const int nlayers = fs.nlayers(), ndf = fs.ndf();
  psy::for_each_cell(
      "invert_local_operator", fs.mesh().last_halo_cell(1),
      KOKKOS_LAMBDA(const int cell) { kernels::invert_local_operator_code(cell, nlayers, mi, m, ndf); });
}

// The functions below work in whichever precision their arguments hold; all
// arguments to one call must share it.

// xy = x y, cell by cell.
template <class Real>
void operator_x_times_y(const OperatorT<Real>& xy, const OperatorT<Real>& x, const OperatorT<Real>& y) {
  const auto out = xy.matrix();
  const Kokkos::View<const Real***> xm = x.matrix(), ym = y.matrix();
  const int nlayers = x.fs_to().nlayers(), ndf1 = x.fs_to().ndf(), ndf2 = x.fs_from().ndf(), ndf3 = y.fs_from().ndf();
  psy::for_each_cell(
      "operator_x_times_y", x.fs_to().mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        kernels::operator_x_times_y_kernel_code(cell, nlayers, out, xm, ym, ndf1, ndf2, ndf3);
      });
}

// --- applying operators -------------------------------------------------------

// lhs += op x, where lhs has dofs shared between cells.
template <class Real>
void matrix_vector(const FieldT<Real>& lhs, const FieldT<Real>& x, const OperatorT<Real>& op) {
  exchange_if_dirty(x);
  const auto l = lhs.data();
  const Kokkos::View<const Real*> xd = x.data();
  const Kokkos::View<const Real***> m = op.matrix();
  const kernels::Dofmap map1 = lhs.fs().dofmap(), map2 = x.fs().dofmap();
  const int nlayers = lhs.fs().nlayers(), ndf1 = lhs.fs().ndf(), ndf2 = x.fs().ndf();
  const Mesh& mesh = lhs.fs().mesh();
  psy::for_each_cell_coloured(
      "matrix_vector", mesh, mesh.last_halo_cell(1),
      KOKKOS_LAMBDA(const int cell) { kernels::matrix_vector_code(cell, nlayers, l, xd, m, ndf1, map1, ndf2, map2); });
  lhs.set_dirty();
}

// lhs += op^T x, where op maps lhs's space to x's space.
template <class Real>
void transpose_matrix_vector(const FieldT<Real>& lhs, const FieldT<Real>& x, const OperatorT<Real>& op) {
  exchange_if_dirty(x);
  if (lhs.fs().ndf() > kernels::max_ndf_w1) throw std::runtime_error("transpose_matrix_vector: space too large");
  const auto l = lhs.data();
  const Kokkos::View<const Real*> xd = x.data();
  const Kokkos::View<const Real***> m = op.matrix();
  const kernels::Dofmap map1 = lhs.fs().dofmap(), map2 = x.fs().dofmap();
  const int nlayers = lhs.fs().nlayers(), ndf1 = lhs.fs().ndf(), ndf2 = x.fs().ndf();
  const Mesh& mesh = lhs.fs().mesh();
  psy::for_each_cell_coloured(
      "transpose_matrix_vector", mesh, mesh.last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        kernels::transpose_matrix_vector_code(cell, nlayers, l, xd, m, ndf1, map1, ndf2, map2);
      });
  lhs.set_dirty();
}

// lhs = op x, where lhs is discontinuous between cells.
template <class Real>
void dg_matrix_vector(const FieldT<Real>& lhs, const FieldT<Real>& x, const OperatorT<Real>& op) {
  const auto l = lhs.data();
  const Kokkos::View<const Real*> xd = x.data();
  const Kokkos::View<const Real***> m = op.matrix();
  const kernels::Dofmap map1 = lhs.fs().dofmap(), map2 = x.fs().dofmap();
  const int nlayers = lhs.fs().nlayers(), ndf1 = lhs.fs().ndf(), ndf2 = x.fs().ndf();
  psy::for_each_cell(
      "dg_matrix_vector", lhs.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        kernels::dg_matrix_vector_code(cell, nlayers, l, xd, m, ndf1, map1, ndf2, map2);
      });
  lhs.set_dirty();
}

// Zeroes the field on the bottom and top boundaries of the domain.
template <class Real>
void enforce_bc(const FieldT<Real>& field) {
  const auto f = field.data();
  const kernels::Dofmap map = field.fs().dofmap();
  const auto bv = boundary_values(field.fs());
  const int nlayers = field.fs().nlayers(), ndf = field.fs().ndf();
  const Mesh& mesh = field.fs().mesh();
  psy::for_each_cell_coloured(
      "enforce_bc", mesh, mesh.last_halo_cell(1),
      KOKKOS_LAMBDA(const int cell) { kernels::enforce_bc_code(cell, nlayers, f, ndf, map, bv); });
  field.set_dirty();
}

// field += the diagonal of op, cell by cell.
template <class Real>
void mm_diagonal(const FieldT<Real>& field, const OperatorT<Real>& op) {
  const auto f = field.data();
  const Kokkos::View<const Real***> m = op.matrix();
  const kernels::Dofmap map = field.fs().dofmap();
  const int nlayers = field.fs().nlayers(), ndf = field.fs().ndf();
  const Mesh& mesh = field.fs().mesh();
  psy::for_each_cell_coloured(
      "mm_diagonal", mesh, mesh.last_halo_cell(1),
      KOKKOS_LAMBDA(const int cell) { kernels::mm_diagonal_kernel_code(cell, nlayers, f, m, ndf, map); });
  field.set_dirty();
}

}  // namespace lfric::ops
