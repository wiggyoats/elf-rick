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
#include "science/fem_kernels.hpp"
#include "science/idealised.hpp"
#include "science/operators.hpp"

namespace lfric::kernels {

using FaceBasis = Kokkos::View<const r_def****>;  // (component, df, point, face)

// Port of hydrostatic_code: adds to r_u the weak form of
// -cp theta_v grad(exner) - grad(geopotential), integrated by parts.
KOKKOS_INLINE_FUNCTION void hydrostatic_code(const int cell, const int nlayers, const Data& r_u, const ConstData& exner,
                                             const ConstData& theta, const ConstData& moist_dyn_gas,
                                             const ConstData& moist_dyn_tot, const ConstData& phi, const r_def cp,
                                             const int ndf_w2, const Dofmap& map_w2, const Basis& w2_basis,
                                             const Basis& w2_diff_basis, const int ndf_w3, const Dofmap& map_w3,
                                             const Basis& w3_basis, const int ndf_wt, const Dofmap& map_wt,
                                             const Basis& wt_basis, const Basis& wt_diff_basis, const int nqp_h,
                                             const int nqp_v, const Weights& wqp_h, const Weights& wqp_v) {
  r_def exner_e[max_ndf_local], phi_e[max_ndf_local], theta_v_e[max_ndf_local];
  for (int k = 0; k < nlayers; ++k) {
    for (int df = 0; df < ndf_w3; ++df) {
      exner_e[df] = exner(map_w3(cell, df) + k);
      phi_e[df] = phi(map_w3(cell, df) + k);
    }
    for (int df = 0; df < ndf_wt; ++df) {
      const int i = map_wt(cell, df) + k;
      theta_v_e[df] = theta(i) * moist_dyn_gas(i) / moist_dyn_tot(i);
    }
    for (int qp2 = 0; qp2 < nqp_v; ++qp2)
      for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
        const int p = qp1 + qp2 * nqp_h;
        r_def exner_at_quad = 0.0, phi_at_quad = 0.0;
        for (int df = 0; df < ndf_w3; ++df) {
          exner_at_quad = exner_at_quad + exner_e[df] * w3_basis(0, df, p);
          phi_at_quad = phi_at_quad + phi_e[df] * w3_basis(0, df, p);
        }
        r_def theta_v_at_quad = 0.0;
        r_def grad_theta_v_at_quad[3] = {0.0, 0.0, 0.0};
        for (int df = 0; df < ndf_wt; ++df) {
          theta_v_at_quad = theta_v_at_quad + theta_v_e[df] * wt_basis(0, df, p);
          for (int d = 0; d < 3; ++d)
            grad_theta_v_at_quad[d] = grad_theta_v_at_quad[d] + theta_v_e[df] * wt_diff_basis(d, df, p);
        }
        for (int df = 0; df < ndf_w2; ++df) {
          const r_def dv = w2_diff_basis(0, df, p);
          r_def dot = 0.0;
          for (int d = 0; d < 3; ++d) dot = dot + grad_theta_v_at_quad[d] * w2_basis(d, df, p);
          const r_def grad_term = cp * exner_at_quad * (theta_v_at_quad * dv + dot);
          const r_def geo_term = -phi_at_quad * dv;
          r_u(map_w2(cell, df) + k) = r_u(map_w2(cell, df) + k) + wqp_h(qp1) * wqp_v(qp2) * (grad_term - geo_term);
        }
      }
  }
}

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

// Port of sphere2cart_vector: a vector given in (east, north, up) components
// at (longitude, latitude) to Cartesian components.
KOKKOS_INLINE_FUNCTION void sphere2cart_vector(const r_def dlambda[3], const r_def lon, const r_def lat, r_def dx[3]) {
  const r_def A[3][3] = {{-Kokkos::sin(lon), Kokkos::cos(lon), 0.0},
                         {-Kokkos::sin(lat) * Kokkos::cos(lon), -Kokkos::sin(lat) * Kokkos::sin(lon), Kokkos::cos(lat)},
                         {Kokkos::cos(lat) * Kokkos::cos(lon), Kokkos::cos(lat) * Kokkos::sin(lon), Kokkos::sin(lat)}};
  r_def A_inv[3][3];
  matrix_invert_3x3(A, A_inv);
  for (int i = 0; i < 3; ++i) {
    r_def s = 0.0;
    for (int j = 0; j < 3; ++j) s = coords::matmul_step(s, A_inv[i][j], dlambda[j]);
    dx[i] = s;
  }
}

// Port of chi2llr for the coordinate systems the port supports.
KOKKOS_INLINE_FUNCTION void chi2llr(const coords::ChiTransform& t, const r_def chi_1, const r_def chi_2,
                                    const r_def chi_3, const int panel, r_def& lon, r_def& lat, r_def& radius) {
  if (t.xyz) {
    idealised::xyz2llr(chi_1, chi_2, chi_3, lon, lat, radius);
  } else {
    radius = chi_3 + t.scaled_radius;
    r_def x, y, z;
    coords::alphabetar2xyz(chi_1, chi_2, radius, panel, x, y, z);
    idealised::xyz2llr(x, y, z, lon, lat, radius);
  }
}

// Port of compute_coriolis_matrix_code on the sphere: the W2 operator for
// 2 Omega x u.
KOKKOS_INLINE_FUNCTION void compute_coriolis_matrix_code(const int cell, const int nlayers, const Matrix& matrix,
                                                         const Geometry& g, const r_def scaled_omega, const int ndf,
                                                         const Basis& basis, const Basis& basis_chi,
                                                         const Basis& diff_basis_chi, const int nqp_h, const int nqp_v,
                                                         const Weights& wqp_h, const Weights& wqp_v) {
  const int ipanel = static_cast<int>(g.panel_id(g.map_pid(cell, 0)));
  r_def chi1_e[max_ndf_chi], chi2_e[max_ndf_chi], chi3_e[max_ndf_chi];
  for (int k = 0; k < nlayers; ++k) {
    gather_chi(g, cell, k, chi1_e, chi2_e, chi3_e);
    const int ik = k + cell * nlayers;
    for (int df = 0; df < ndf; ++df)
      for (int df2 = 0; df2 < ndf; ++df2) matrix(ik, df, df2) = 0.0;
    for (int qp2 = 0; qp2 < nqp_v; ++qp2)
      for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
        const int p = qp1 + qp2 * nqp_h;
        // rotation_vector_sphere
        r_def c[3] = {0.0, 0.0, 0.0};
        for (int df = 0; df < g.ndf_chi; ++df) {
          c[0] = c[0] + chi1_e[df] * basis_chi(0, df, p);
          c[1] = c[1] + chi2_e[df] * basis_chi(0, df, p);
          c[2] = c[2] + chi3_e[df] * basis_chi(0, df, p);
        }
        r_def lon, lat, r;
        chi2llr(g.transform, c[0], c[1], c[2], ipanel, lon, lat, r);
        const r_def local[3] = {0.0, 2.0 * scaled_omega * Kokkos::cos(lat), 2.0 * scaled_omega * Kokkos::sin(lat)};
        r_def rotation_vector[3];
        sphere2cart_vector(local, lon, lat, rotation_vector);

        r_def jac[3][3], dj;
        coords::quadrature_coordinate_jacobian(g.transform, g.ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                              diff_basis_chi, p, jac, dj);
        for (int df2 = 0; df2 < ndf; ++df2) {
          r_def jac_u[3];
          for (int i = 0; i < 3; ++i) {
            r_def s = 0.0;
            for (int j = 0; j < 3; ++j) s = coords::matmul_step(s, jac[i][j], basis(j, df2, p));
            jac_u[i] = s;
          }
          const r_def cross[3] = {rotation_vector[1] * jac_u[2] - rotation_vector[2] * jac_u[1],
                                  rotation_vector[2] * jac_u[0] - rotation_vector[0] * jac_u[2],
                                  rotation_vector[0] * jac_u[1] - rotation_vector[1] * jac_u[0]};
          r_def omega_cross_u[3];
          for (int i = 0; i < 3; ++i) omega_cross_u[i] = wqp_h(qp1) * wqp_v(qp2) * cross[i] / dj;
          for (int df = 0; df < ndf; ++df) {
            r_def dot = 0.0;
            for (int i = 0; i < 3; ++i) {
              r_def s = 0.0;
              for (int j = 0; j < 3; ++j) s = coords::matmul_step(s, jac[i][j], basis(j, df, p));
              dot = dot + s * omega_cross_u[i];
            }
            matrix(ik, df, df2) = matrix(ik, df, df2) - dot;
          }
        }
      }
  }
}

// Port of project_eos_pressure_code: Exner pressure from density and
// potential temperature through the equation of state, projected into W3.
KOKKOS_INLINE_FUNCTION void project_eos_pressure_code(
    const int cell, const int nlayers, const Data& exner, const ConstData& rho, const ConstData& theta,
    const ConstData& moist_dyn_gas, const Geometry& g, const ConstMatrix& m3_inv, const int ndf_w3,
    const Dofmap& map_w3, const Basis& w3_basis, const int ndf_wt, const Dofmap& map_wt, const Basis& wt_basis,
    const Basis& chi_basis, const Basis& chi_diff_basis, const int nqp_h, const int nqp_v, const Weights& wqp_h,
    const Weights& wqp_v, const r_def rd, const r_def p_zero, const r_def kappa) {
  const int ipanel = static_cast<int>(g.panel_id(g.map_pid(cell, 0)));
  r_def chi1_e[max_ndf_chi], chi2_e[max_ndf_chi], chi3_e[max_ndf_chi];
  r_def rho_e[max_ndf_local], r_exner[max_ndf_local], theta_vd_e[max_ndf_local];
  for (int k = 0; k < nlayers; ++k) {
    gather_chi(g, cell, k, chi1_e, chi2_e, chi3_e);
    for (int df = 0; df < ndf_w3; ++df) {
      rho_e[df] = rho(map_w3(cell, df) + k);
      r_exner[df] = 0.0;
    }
    for (int df = 0; df < ndf_wt; ++df) {
      const int i = map_wt(cell, df) + k;
      theta_vd_e[df] = theta(i) * moist_dyn_gas(i);
    }
    for (int qp2 = 0; qp2 < nqp_v; ++qp2)
      for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
        const int p = qp1 + qp2 * nqp_h;
        r_def jac[3][3], dj;
        coords::quadrature_coordinate_jacobian(g.transform, g.ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, chi_basis,
                                              chi_diff_basis, p, jac, dj);
        r_def rho_at_quad = 0.0;
        for (int df = 0; df < ndf_w3; ++df) rho_at_quad = rho_at_quad + rho_e[df] * w3_basis(0, df, p);
        r_def theta_vd_at_quad = 0.0;
        for (int df = 0; df < ndf_wt; ++df) theta_vd_at_quad = theta_vd_at_quad + theta_vd_e[df] * wt_basis(0, df, p);
        // calc_exner_pointwise
        const r_def exner_pointwise = Kokkos::pow(rd * rho_at_quad * theta_vd_at_quad / p_zero, kappa / (1.0 - kappa));
        const r_def exner_at_quad = wqp_h(qp1) * wqp_v(qp2) * dj * exner_pointwise;
        for (int df = 0; df < ndf_w3; ++df) r_exner[df] = r_exner[df] + w3_basis(0, df, p) * exner_at_quad;
      }
    const int ik = k + cell * nlayers;
    for (int df = 0; df < ndf_w3; ++df) {
      r_def s = 0.0;
      for (int df2 = 0; df2 < ndf_w3; ++df2) s = coords::matmul_step(s, m3_inv(ik, df, df2), r_exner[df2]);
      exner(map_w3(cell, df) + k) = s;
    }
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

// phi = the geopotential at the W3 nodes.
inline void compute_geopotential(const Field& phi, const Field& height_w3, const r_def gravity,
                                 const r_def planet_radius, const bool shallow) {
  exchange_if_dirty(height_w3);
  const auto p = phi.data();
  const kernels::ConstData h = height_w3.data();
  const kernels::Dofmap map = phi.fs().dofmap();
  const int nlayers = phi.fs().nlayers(), ndf = phi.fs().ndf();
  const r_def shallow_switch = shallow ? 1.0 : 0.0;
  psy::for_each_cell(
      "compute_geopotential", phi.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        for (int df = 0; df < ndf; ++df)
          for (int k = 0; k < nlayers; ++k) {
            const r_def height = h(map(cell, df) + k);
            const r_def phi_shallow = gravity * height;
            const r_def phi_deep = gravity * planet_radius * height / (planet_radius + height);
            p(map(cell, df) + k) = shallow_switch * phi_shallow + (1.0 - shallow_switch) * phi_deep;
          }
      });
  phi.set_dirty();
}

// coriolis = the W2 operator for the Coriolis term on the sphere.
inline void compute_coriolis_matrix(const Operator& coriolis, const Coordinates& c, const r_def scaled_omega,
                                    const kernels::QuadratureViews& q) {
  const auto g = make_geometry(c);
  const FunctionSpace& fs = coriolis.fs_to();
  if (q.nqp_h * q.nqp_v > kernels::max_nqp) throw std::runtime_error("compute_coriolis_matrix: quadrature too large");
  const kernels::Basis basis = fs.basis_at(q.points, false);
  const kernels::Basis basis_chi = c.chi[0].fs().basis_at(q.points, false);
  const kernels::Basis diff_basis_chi = c.chi[0].fs().basis_at(q.points, true);
  const auto m = coriolis.matrix();
  const int nlayers = fs.nlayers(), ndf = fs.ndf(), nqp_h = q.nqp_h, nqp_v = q.nqp_v;
  const auto wh = q.wqp_h, wv = q.wqp_v;
  psy::for_each_cell(
      "compute_coriolis_matrix", fs.mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        kernels::compute_coriolis_matrix_code(cell, nlayers, m, g, scaled_omega, ndf, basis, basis_chi, diff_basis_chi,
                                              nqp_h, nqp_v, wh, wv);
      });
}

// The fields a pressure-gradient calculation reads, brought up to date.
struct ThermodynamicState {
  const Field &exner, &theta, &moist_dyn_gas, &moist_dyn_tot;
};

// r_u += the volume part of the pressure gradient and geopotential terms.
inline void hydrostatic(const Field& r_u, const ThermodynamicState& s, const Field& phi, const r_def cp,
                        const kernels::QuadratureViews& q) {
  for (const Field* f : {&s.exner, &s.theta, &s.moist_dyn_gas, &s.moist_dyn_tot, &phi}) exchange_if_dirty(*f);
  const FunctionSpace &w2 = r_u.fs(), &w3 = s.exner.fs(), &wt = s.theta.fs();
  const kernels::Basis w2_basis = w2.basis_at(q.points, false), w2_diff_basis = w2.basis_at(q.points, true);
  const kernels::Basis w3_basis = w3.basis_at(q.points, false);
  const kernels::Basis wt_basis = wt.basis_at(q.points, false), wt_diff_basis = wt.basis_at(q.points, true);
  const auto ru = r_u.data();
  const kernels::ConstData exner = s.exner.data(), theta = s.theta.data(), gas = s.moist_dyn_gas.data(),
                           tot = s.moist_dyn_tot.data(), ph = phi.data();
  const kernels::Dofmap map_w2 = w2.dofmap(), map_w3 = w3.dofmap(), map_wt = wt.dofmap();
  const int nlayers = w2.nlayers(), ndf_w2 = w2.ndf(), ndf_w3 = w3.ndf(), ndf_wt = wt.ndf();
  const int nqp_h = q.nqp_h, nqp_v = q.nqp_v;
  const auto wh = q.wqp_h, wv = q.wqp_v;
  const Mesh& mesh = w2.mesh();
  psy::for_each_cell_coloured(
      "hydrostatic", mesh, mesh.last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        kernels::hydrostatic_code(cell, nlayers, ru, exner, theta, gas, tot, ph, cp, ndf_w2, map_w2, w2_basis,
                                  w2_diff_basis, ndf_w3, map_w3, w3_basis, ndf_wt, map_wt, wt_basis, wt_diff_basis,
                                  nqp_h, nqp_v, wh, wv);
      });
  r_u.set_dirty();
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
  const auto g = make_geometry(c);
  exchange_if_dirty(theta);
  exchange_if_dirty(moist_dyn_gas);
  const FunctionSpace &w3 = exner.fs(), &wt = theta.fs();
  const kernels::Basis w3_basis = w3.basis_at(q.points, false), wt_basis = wt.basis_at(q.points, false);
  const kernels::Basis chi_basis = c.chi[0].fs().basis_at(q.points, false);
  const kernels::Basis chi_diff_basis = c.chi[0].fs().basis_at(q.points, true);
  const auto ex = exner.data();
  const kernels::ConstData rh = rho.data(), th = theta.data(), gas = moist_dyn_gas.data();
  const kernels::ConstMatrix m = m3_inv.matrix();
  const kernels::Dofmap map_w3 = w3.dofmap(), map_wt = wt.dofmap();
  const int nlayers = w3.nlayers(), ndf_w3 = w3.ndf(), ndf_wt = wt.ndf(), nqp_h = q.nqp_h, nqp_v = q.nqp_v;
  const auto wh = q.wqp_h, wv = q.wqp_v;
  psy::for_each_cell(
      "project_eos_pressure", w3.mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        kernels::project_eos_pressure_code(cell, nlayers, ex, rh, th, gas, g, m, ndf_w3, map_w3, w3_basis, ndf_wt,
                                           map_wt, wt_basis, chi_basis, chi_diff_basis, nqp_h, nqp_v, wh, wv, rd,
                                           p_zero, kappa);
      });
  exner.set_dirty();
}

}  // namespace lfric::ops
