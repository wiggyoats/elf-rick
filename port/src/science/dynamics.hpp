// Kernels of the nonlinear dynamical core: ports of gungho's core_dynamics
// kernels (pressure gradient, hydrostatic term, Coriolis, geopotential and the
// Exner pressure diagnosed from the equation of state) and the loops that run
// them. All in 64 bits.
#pragma once

#include <Kokkos_Core.hpp>

#include <array>
#include <stdexcept>
#include <vector>

#include "driver/coordinates.hpp"
#include "infrastructure/field.hpp"
#include "infrastructure/operator.hpp"
#include "infrastructure/psy.hpp"
#include "infrastructure/quadrature.hpp"
#include "science/coordinates.hpp"
#include "science/dynamics_kernels.hpp"
#include "science/fem_kernels.hpp"
#include "science/idealised.hpp"
#include "science/operators.hpp"

namespace lfric::kernels {

using FaceBasis = Kokkos::View<const r_def****>;  // (component, df, point, face)

// Port of pressure_gradient_bd_code: the boundary term left by integrating
// the pressure gradient by parts, on the cell's four side faces. Exner
// pressure on a face is the mean of the two cells that share it.
KOKKOS_INLINE_FUNCTION void pressure_gradient_bd_code(
    const int cell, const int nlayers, const Data& r_u_bd, const ConstData& exner, const int stencil_w3_size,
    const Kokkos::View<const int***>& stencil_w3_map, const ConstData& theta, const ConstData& moist_dyn_gas,
    const ConstData& moist_dyn_tot, const r_def cp, const int ndf_w2, const Dofmap& map_w2,
    const FaceBasis& w2_basis_face, const int ndf_w3, const FaceBasis& w3_basis_face, const int ndf_wtheta,
    const Dofmap& map_wtheta, const FaceBasis& wtheta_basis_face, const Kokkos::View<const int**>& adjacent_face,
    const int nqp_f, const Kokkos::View<const r_def**>& wqp_f) {
  if (stencil_w3_size < 5) return;
  // Outward normals of the faces W, S, E, N.
  const r_def normal[4][3] = {{-1.0, 0.0, 0.0}, {0.0, -1.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}};
  r_def exner_e[max_ndf_local], exner_next_e[max_ndf_local], theta_v_e[max_ndf_local];
  r_def pressure_gradient_bd_e[max_ndf_vector];
  for (int k = 0; k < nlayers; ++k) {
    for (int df = 0; df < ndf_w2; ++df) pressure_gradient_bd_e[df] = 0.0;
    for (int face = 0; face < 4; ++face) {
      const int face_next = adjacent_face(cell, face);
      for (int df = 0; df < ndf_w3; ++df) {
        exner_e[df] = exner(stencil_w3_map(cell, 0, df) + k);
        exner_next_e[df] = exner(stencil_w3_map(cell, face + 1, df) + k);
      }
      for (int df = 0; df < ndf_wtheta; ++df) {
        const int i = map_wtheta(cell, df) + k;
        theta_v_e[df] = theta(i) * moist_dyn_gas(i) / moist_dyn_tot(i);
      }
      for (int qp = 0; qp < nqp_f; ++qp) {
        r_def exner_av = 0.0;
        for (int df = 0; df < ndf_w3; ++df)
          exner_av = exner_av + 0.5 * (exner_e[df] * w3_basis_face(0, df, qp, face) +
                                       exner_next_e[df] * w3_basis_face(0, df, qp, face_next));
        r_def theta_v_at_fquad = 0.0;
        for (int df = 0; df < ndf_wtheta; ++df)
          theta_v_at_fquad = theta_v_at_fquad + theta_v_e[df] * wtheta_basis_face(0, df, qp, face);
        for (int df = 0; df < ndf_w2; ++df) {
          r_def v_dot_n = 0.0;
          for (int d = 0; d < 3; ++d) v_dot_n = v_dot_n + w2_basis_face(d, df, qp, face) * normal[face][d];
          const r_def bdary_term = -(cp * v_dot_n * theta_v_at_fquad * exner_av);
          pressure_gradient_bd_e[df] = pressure_gradient_bd_e[df] + wqp_f(qp, face) * bdary_term;
        }
      }
    }
    for (int df = 0; df < ndf_w2; ++df)
      r_u_bd(map_w2(cell, df) + k) = r_u_bd(map_w2(cell, df) + k) + pressure_gradient_bd_e[df];
  }
}

}  // namespace lfric::kernels

namespace lfric::ops {

// A function space's basis at the points of a face quadrature rule.
inline kernels::FaceBasis face_basis(const FunctionSpace& fs, const QuadratureFace& q) {
  const kernels::Basis first = fs.basis_at(q.points[0], false);
  Kokkos::View<r_def****> out("basis_face", first.extent(0), first.extent(1), q.np, 4);
  const auto host = Kokkos::create_mirror_view(out);
  for (int face = 0; face < 4; ++face) {
    const auto b = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), fs.basis_at(q.points[face], false));
    for (std::size_t d = 0; d < b.extent(0); ++d)
      for (std::size_t df = 0; df < b.extent(1); ++df)
        for (int p = 0; p < q.np; ++p) host(d, df, p, face) = b(d, df, p);
  }
  Kokkos::deep_copy(out, host);
  return out;
}

// For each cell and side face, which face of the neighbouring cell it is.
// Port of calc_face_id_in_adjacent_cell (zero-based).
inline Kokkos::View<const int**> adjacent_face(const Mesh& mesh) {
  const int ncells = mesh.ncells_2d_with_ghost();
  Kokkos::View<int**> out("adjacent_face", ncells, 4);
  const auto host = Kokkos::create_mirror_view(out);
  for (int cell = 0; cell < ncells; ++cell)
    for (int face = 0; face < 4; ++face) {
      const int next_cell = mesh.cell_next(face, cell);
      host(cell, face) = (face + 2) % 4;  // no neighbour held here: the opposite face
      if (next_cell >= 0)
        for (int next_face = 0; next_face < 4; ++next_face)
          if (mesh.cell_next(next_face, next_cell) == cell) host(cell, face) = next_face;
    }
  Kokkos::deep_copy(out, host);
  return out;
}

// phi = the geopotential at the W3 nodes. (An owned-cell loop over discontinuous fields: PSyclone makes no halo
// exchange, and neither does invoke.)
inline void compute_geopotential(const Field& phi, const Field& height_w3, const r_def gravity,
                                 const r_def planet_radius, const bool shallow) {
  psy::invoke(kernels::compute_geopotential_kernel{}, phi, height_w3, gravity, planet_radius, shallow);
}

// coriolis = the W2 operator for the Coriolis term on the sphere.
inline void compute_coriolis_matrix(const Operator& coriolis, const Coordinates& c, const r_def scaled_omega,
                                    const kernels::QuadratureViews& q) {
  check_coordinates(c);
  if (q.nqp_h * q.nqp_v > kernels::max_nqp) throw std::runtime_error("compute_coriolis_matrix: quadrature too large");
  psy::invoke(kernels::compute_coriolis_matrix_kernel{c.transform}, coriolis, c.chi, c.panel_id, scaled_omega,
              0.0 /* f_lat: f-plane only */, q);
}

// The fields a pressure-gradient calculation reads, brought up to date. moist_dyn_fac is the third moisture factor
// the Fortran hydrostatic kernel is given (it does not use it); callers that leave it out get moist_dyn_tot there.
struct ThermodynamicState {
  const Field &exner, &theta, &moist_dyn_gas, &moist_dyn_tot;
  const Field* moist_dyn_fac = nullptr;
};

// r_u += the volume part of the pressure gradient and geopotential terms.
inline void hydrostatic(const Field& r_u, const ThermodynamicState& s, const Field& phi, const r_def cp,
                        const kernels::QuadratureViews& q) {
  const std::array<Field, 3> moist_dyn{s.moist_dyn_gas, s.moist_dyn_tot,
                                       s.moist_dyn_fac ? *s.moist_dyn_fac : s.moist_dyn_tot};
  psy::invoke(kernels::hydrostatic_kernel{}, r_u, s.exner, s.theta, moist_dyn, phi, cp, q);
}

// r_u += the boundary part of the pressure gradient.
inline void pressure_gradient_bd(const Field& r_u, const ThermodynamicState& s, const r_def cp,
                                 const QuadratureFace& qf) {
  for (const Field* f : {&s.exner, &s.theta, &s.moist_dyn_gas, &s.moist_dyn_tot}) exchange_if_dirty(*f);
  const FunctionSpace &w2 = r_u.fs(), &w3 = s.exner.fs(), &wt = s.theta.fs();
  const kernels::FaceBasis w2_basis = face_basis(w2, qf), w3_basis = face_basis(w3, qf), wt_basis = face_basis(wt, qf);
  Kokkos::View<r_def**> weights("wqp_f", qf.np, 4);
  {
    const auto host = Kokkos::create_mirror_view(weights);
    for (int face = 0; face < 4; ++face)
      for (int p = 0; p < qf.np; ++p) host(p, face) = qf.weights[face][p];
    Kokkos::deep_copy(weights, host);
  }
  const Kokkos::View<const r_def**> wqp_f = weights;
  const StencilDofmap& st = w3.stencil_cross(1);
  const Kokkos::View<const int***> stencil = st.dofmap;
  const Kokkos::View<const int*> stencil_size = st.local_size;
  const Mesh& mesh = w2.mesh();
  const auto adjacent = adjacent_face(mesh);
  const auto ru = r_u.data();
  const kernels::ConstData exner = s.exner.data(), theta = s.theta.data(), gas = s.moist_dyn_gas.data(),
                           tot = s.moist_dyn_tot.data();
  const kernels::Dofmap map_w2 = w2.dofmap(), map_wt = wt.dofmap();
  const int nlayers = w2.nlayers(), ndf_w2 = w2.ndf(), ndf_w3 = w3.ndf(), ndf_wt = wt.ndf(), nqp_f = qf.np;
  psy::for_each_cell_coloured(
      "pressure_gradient_bd", mesh, mesh.last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        kernels::pressure_gradient_bd_code(cell, nlayers, ru, exner, stencil_size(cell), stencil, theta, gas, tot, cp,
                                           ndf_w2, map_w2, w2_basis, ndf_w3, w3_basis, ndf_wt, map_wt, wt_basis,
                                           adjacent, nqp_f, wqp_f);
      });
  r_u.set_dirty();
}

// exner = the equation of state applied to rho and theta, projected into W3.
inline void project_eos_pressure(const Field& exner, const Field& rho, const Field& theta, const Field& moist_dyn_gas,
                                 const Coordinates& c, const Operator& m3_inv, const kernels::QuadratureViews& q,
                                 const r_def rd, const r_def p_zero, const r_def kappa) {
  check_coordinates(c);
  psy::invoke(kernels::project_eos_pressure_kernel{c.transform, rd, p_zero, kappa}, exner, rho, theta, moist_dyn_gas,
              c.chi, c.panel_id, m3_inv, q);
}

}  // namespace lfric::ops
