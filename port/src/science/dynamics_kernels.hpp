// Kernels of the nonlinear dynamical core: ports of gungho's core_dynamics
// kernels (geopotential, Coriolis, hydrostatic term and the Exner pressure
// diagnosed from the equation of state), each a functor with the Fortran's
// metadata, run by psy::invoke from the ops:: functions of science/dynamics.hpp.
// Basis arrays are indexed (component, df, point) with point = qp_h + qp_v * nqp_h.
// All in 64 bits.
#pragma once

#include <Kokkos_Core.hpp>

#include "infrastructure/kernel.hpp"
#include "science/coordinates.hpp"
#include "science/fem_kernels.hpp"
#include "science/idealised.hpp"
#include "science/kernels.hpp"

namespace lfric::kernels {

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
  } else if (t.lonlat) {
    radius = chi_3 + t.scaled_radius;
    if (t.to_rotate) {
      r_def v[3], w[3];
      coords::llr2xyz(chi_1, chi_2, radius, v[0], v[1], v[2]);
      coords::matvec3(t.rot, v, w);
      coords::xyz2ll(w[0], w[1], w[2], lon, lat);
    } else {
      lon = chi_1;
      lat = chi_2;
    }
  } else {
    radius = chi_3 + t.scaled_radius;
    r_def x, y, z;
    coords::alphabetar2xyz(chi_1, chi_2, radius, panel, x, y, z);
    idealised::xyz2llr(x, y, z, lon, lat, radius);
  }
}

// Port of compute_geopotential_code: phi = the geopotential at the W3 nodes.
// (lfric_apps gungho core_dynamics/compute_geopotential_kernel_mod.F90)
struct compute_geopotential_kernel {
  static constexpr const char* name = "compute_geopotential";
  static constexpr auto meta_args = psy::args(psy::field(psy::GH_REAL, psy::GH_WRITE, psy::W3),  // phi
                                              psy::field(psy::GH_REAL, psy::GH_READ, psy::W3),   // height
                                              psy::scalar(psy::GH_REAL, psy::GH_READ),           // gravity
                                              psy::scalar(psy::GH_REAL, psy::GH_READ),           // planet_radius
                                              psy::scalar(psy::GH_LOGICAL, psy::GH_READ));       // shallow
  static constexpr auto operates_on = psy::CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& phi, const psy::in<>& height,
                               const r_def gravity, const r_def planet_radius, const bool shallow) const {
    // The Fortran turns the logical into a real 0/1 switch.
    const r_def shallow_switch = shallow ? 1.0 : 0.0;
    for (int df = 0; df < phi.ndf(); ++df)
      for (int k = 0; k < col.nlayers; ++k) {
        const r_def h = height(df, k);
        const r_def phi_shallow = gravity * h;
        const r_def phi_deep = gravity * planet_radius * h / (planet_radius + h);
        phi(df, k) = shallow_switch * phi_shallow + (1.0 - shallow_switch) * phi_deep;
      }
  }
};

// Port of compute_coriolis_matrix_code: the W2 operator for 2 Omega x u. On the
// sphere the rotation vector follows the coordinates (rotation_vector_sphere); on a
// planar mesh (f-plane) it is (0, 2 omega cos f_lat, 2 omega sin f_lat) everywhere
// (rotation_vector_fplane).
// (lfric_apps gungho core_dynamics/compute_coriolis_matrix_kernel_mod.F90)
struct compute_coriolis_matrix_kernel {
  static constexpr const char* name = "compute_coriolis_matrix";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args =
      psy::args(psy::operator_(psy::GH_REAL, psy::GH_WRITE, psy::W2, psy::W2),                      // matrix
                psy::field_vector<3>(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(9)),                 // chi
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(3)),             // panel_id
                psy::scalar(psy::GH_REAL, psy::GH_READ),                                             // omega
                psy::scalar(psy::GH_REAL, psy::GH_READ));                                            // f_lat
  static constexpr auto meta_funcs = psy::funcs(psy::func(psy::W2, psy::GH_BASIS),
                                                psy::func(psy::ANY_SPACE(9), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = psy::CELL_COLUMN;
  coords::ChiTransform transform;
  bool planar = false;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<>& matrix,
                               const psy::in_vector<3>& chi, const psy::in<>& panel_id, const r_def scaled_omega,
                               const r_def f_lat, const psy::Basis& basis, const psy::Basis& basis_chi,
                               const psy::Basis& diff_basis_chi, const psy::Quadrature& qr) const {
    const int ndf = matrix.ndf_from(), ndf_chi = chi.ndf(), nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[max_ndf_chi], chi2_e[max_ndf_chi], chi3_e[max_ndf_chi];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
      }
      for (int df = 0; df < ndf; ++df)
        for (int df2 = 0; df2 < ndf; ++df2) matrix(k, df, df2) = 0.0;
      for (int qp2 = 0; qp2 < nqp_v; ++qp2)
        for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
          const int p = qp1 + qp2 * nqp_h;
          r_def rotation_vector[3];
          if (planar) {
            // rotation_vector_fplane
            rotation_vector[0] = 0.0;
            rotation_vector[1] = 2.0 * scaled_omega * Kokkos::cos(f_lat);
            rotation_vector[2] = 2.0 * scaled_omega * Kokkos::sin(f_lat);
          } else {
            // rotation_vector_sphere
            r_def c[3] = {0.0, 0.0, 0.0};
            for (int df = 0; df < ndf_chi; ++df) {
              c[0] = c[0] + chi1_e[df] * basis_chi(0, df, p);
              c[1] = c[1] + chi2_e[df] * basis_chi(0, df, p);
              c[2] = c[2] + chi3_e[df] * basis_chi(0, df, p);
            }
            r_def lon, lat, r;
            chi2llr(transform, c[0], c[1], c[2], ipanel, lon, lat, r);
            const r_def local[3] = {0.0, 2.0 * scaled_omega * Kokkos::cos(lat), 2.0 * scaled_omega * Kokkos::sin(lat)};
            sphere2cart_vector(local, lon, lat, rotation_vector);
          }

          r_def jac[3][3], dj;
          coords::quadrature_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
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
            for (int i = 0; i < 3; ++i) omega_cross_u[i] = qr.wqp_h(qp1) * qr.wqp_v(qp2) * cross[i] / dj;
            for (int df = 0; df < ndf; ++df) {
              r_def dot = 0.0;
              for (int i = 0; i < 3; ++i) {
                r_def s = 0.0;
                for (int j = 0; j < 3; ++j) s = coords::matmul_step(s, jac[i][j], basis(j, df, p));
                dot = dot + s * omega_cross_u[i];
              }
              matrix(k, df, df2) = matrix(k, df, df2) - dot;
            }
          }
        }
    }
  }
};

// Port of pressure_gradient_bd_kernel_mod: the boundary term left by integrating the pressure gradient by parts, on
// the cell's four side faces. Exner pressure on a face is the mean of the two cells that share it (a CROSS stencil of
// depth 1), so the loop to the depth-1 halo reads exner to depth 2.
struct pressure_gradient_bd_kernel {
  static constexpr const char* name = "pressure_gradient_bd";
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_INC, psy::W2),                                      // r_u_bd
                psy::field(psy::GH_REAL, psy::GH_READ, psy::W3, psy::STENCIL(psy::CROSS)),           // exner
                psy::field(psy::GH_REAL, psy::GH_READ, psy::Wtheta),                                 // theta
                psy::field_vector<3>(psy::GH_REAL, psy::GH_READ, psy::Wtheta),                       // moist_dyn
                psy::scalar(psy::GH_REAL, psy::GH_READ));                                            // cp
  static constexpr auto meta_funcs = psy::funcs(psy::func(psy::W2, psy::GH_BASIS), psy::func(psy::W3, psy::GH_BASIS),
                                                psy::func(psy::Wtheta, psy::GH_BASIS));
  static constexpr auto meta_mesh = psy::mesh_properties(psy::ADJACENT_FACE);
  static constexpr auto meta_reference_element =
      psy::reference_element_properties(psy::OUTWARD_NORMALS_TO_HORIZONTAL_FACES);
  static constexpr auto operates_on = psy::CELL_COLUMN;
  static constexpr auto gh_shape = psy::GH_QUADRATURE_FACE;
  // Positions in the moisture factors vector (moist_dyn_gas, moist_dyn_tot, moist_dyn_fac).
  static constexpr int gas_law = 0, total_mass = 1;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& r_u_bd, const psy::in_stencil<>& exner,
                               const psy::in<>& theta, const psy::in_vector<3>& moist_dyn, const r_def cp,
                               const psy::FaceBasis& w2_basis_face, const psy::FaceBasis& w3_basis_face,
                               const psy::FaceBasis& wtheta_basis_face, const int nfaces_re_h,
                               const psy::ReferenceNormals& outward_normals_to_horizontal_faces,
                               const psy::AdjacentFaces& opposite_face, const psy::FaceQuadrature& qr) const {
    // Near the edge of a regional domain the stencil has fewer than 5 cells: nothing to do (LFRic ticket #2958).
    if (exner.size() < 5) return;
    const int ndf_w2 = r_u_bd.ndf(), ndf_w3 = exner.ndf(), ndf_wtheta = theta.ndf(), nqp_f = qr.nqp_f;
    r_def exner_e[max_ndf_local], exner_next_e[max_ndf_local], theta_v_e[max_ndf_local];
    r_def pressure_gradient_bd_e[max_ndf_vector];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_w2; ++df) pressure_gradient_bd_e[df] = 0.0;
      for (int face = 0; face < nfaces_re_h; ++face) {
        // The face of the neighbouring cell that this face is.
        const int face_next = opposite_face(face);
        for (int df = 0; df < ndf_w3; ++df) {
          exner_e[df] = exner(0, df, k);
          exner_next_e[df] = exner(face + 1, df, k);
        }
        for (int df = 0; df < ndf_wtheta; ++df)
          theta_v_e[df] = theta(df, k) * moist_dyn(gas_law, df, k) / moist_dyn(total_mass, df, k);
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
            for (int d = 0; d < 3; ++d)
              v_dot_n = v_dot_n + w2_basis_face(d, df, qp, face) * outward_normals_to_horizontal_faces(d, face);
            const r_def bdary_term = -(cp * v_dot_n * theta_v_at_fquad * exner_av);
            pressure_gradient_bd_e[df] = pressure_gradient_bd_e[df] + qr.wqp_f(qp, face) * bdary_term;
          }
        }
      }
      for (int df = 0; df < ndf_w2; ++df) r_u_bd(df, k) = r_u_bd(df, k) + pressure_gradient_bd_e[df];
    }
  }
};

// Port of hydrostatic_code: adds to r_u the weak form of
// -cp theta_v grad(exner) - grad(geopotential), integrated by parts. The Fortran's
// third moisture factor (moist_dyn_fac) is not used in the arithmetic.
// (lfric_apps gungho core_dynamics/hydrostatic_kernel_mod.F90)
struct hydrostatic_kernel {
  static constexpr const char* name = "hydrostatic";
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_INC, psy::ANY_W2),                    // r_u
                psy::field(psy::GH_REAL, psy::GH_READ, psy::W3),                       // exner
                psy::field(psy::GH_REAL, psy::GH_READ, psy::Wtheta),                   // theta
                psy::field_vector<3>(psy::GH_REAL, psy::GH_READ, psy::Wtheta),         // moist_dyn
                psy::field(psy::GH_REAL, psy::GH_READ, psy::W3),                       // phi
                psy::scalar(psy::GH_REAL, psy::GH_READ));                              // cp
  static constexpr auto meta_funcs = psy::funcs(psy::func(psy::ANY_W2, psy::GH_BASIS, psy::GH_DIFF_BASIS),
                                                psy::func(psy::W3, psy::GH_BASIS),
                                                psy::func(psy::Wtheta, psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = psy::CELL_COLUMN;
  // Positions in the moisture factors vector (moist_dyn_gas, moist_dyn_tot, moist_dyn_fac).
  static constexpr int gas_law = 0, total_mass = 1;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& r_u, const psy::in<>& exner,
                               const psy::in<>& theta, const psy::in_vector<3>& moist_dyn, const psy::in<>& phi,
                               const r_def cp, const psy::Basis& w2_basis, const psy::Basis& w2_diff_basis,
                               const psy::Basis& w3_basis, const psy::Basis& wt_basis, const psy::Basis& wt_diff_basis,
                               const psy::Quadrature& qr) const {
    const int ndf_w2 = r_u.ndf(), ndf_w3 = exner.ndf(), ndf_wt = theta.ndf(), nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    r_def exner_e[max_ndf_local], phi_e[max_ndf_local], theta_v_e[max_ndf_local];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_w3; ++df) {
        exner_e[df] = exner(df, k);
        phi_e[df] = phi(df, k);
      }
      for (int df = 0; df < ndf_wt; ++df)
        theta_v_e[df] = theta(df, k) * moist_dyn(gas_law, df, k) / moist_dyn(total_mass, df, k);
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
            r_u(df, k) = r_u(df, k) + qr.wqp_h(qp1) * qr.wqp_v(qp2) * (grad_term - geo_term);
          }
        }
    }
  }
};

// Port of project_eos_pressure_code: Exner pressure from density and
// potential temperature through the equation of state, projected into W3.
// rd, p_zero and kappa come from the Fortran's configuration modules.
// (lfric_apps gungho core_dynamics/project_eos_pressure_kernel_mod.F90)
struct project_eos_pressure_kernel {
  static constexpr const char* name = "project_eos_pressure";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_WRITE, psy::W3),                          // exner
                psy::field(psy::GH_REAL, psy::GH_READ, psy::W3),                           // rho
                psy::field(psy::GH_REAL, psy::GH_READ, psy::Wtheta),                       // theta
                psy::field(psy::GH_REAL, psy::GH_READ, psy::Wtheta),                       // moist_dyn_gas
                psy::field_vector<3>(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(2)),       // chi
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(3)),   // panel_id
                psy::operator_(psy::GH_REAL, psy::GH_READ, psy::W3, psy::W3));             // m3_inv
  static constexpr auto meta_funcs = psy::funcs(psy::func(psy::W3, psy::GH_BASIS), psy::func(psy::Wtheta, psy::GH_BASIS),
                                                psy::func(psy::ANY_SPACE(2), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = psy::CELL_COLUMN;
  coords::ChiTransform transform;
  r_def rd, p_zero, kappa;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& exner, const psy::in<>& rho,
                               const psy::in<>& theta, const psy::in<>& moist_dyn_gas, const psy::in_vector<3>& chi,
                               const psy::in<>& panel_id, const psy::in_operator<>& m3_inv, const psy::Basis& w3_basis,
                               const psy::Basis& wt_basis, const psy::Basis& chi_basis,
                               const psy::Basis& chi_diff_basis, const psy::Quadrature& qr) const {
    const int ndf_w3 = exner.ndf(), ndf_wt = theta.ndf(), ndf_chi = chi.ndf(), nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[max_ndf_chi], chi2_e[max_ndf_chi], chi3_e[max_ndf_chi];
    r_def rho_e[max_ndf_local], r_exner[max_ndf_local], theta_vd_e[max_ndf_local];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
      }
      for (int df = 0; df < ndf_w3; ++df) {
        rho_e[df] = rho(df, k);
        r_exner[df] = 0.0;
      }
      for (int df = 0; df < ndf_wt; ++df) theta_vd_e[df] = theta(df, k) * moist_dyn_gas(df, k);
      for (int qp2 = 0; qp2 < nqp_v; ++qp2)
        for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
          const int p = qp1 + qp2 * nqp_h;
          r_def jac[3][3], dj;
          coords::quadrature_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, chi_basis,
                                                 chi_diff_basis, p, jac, dj);
          r_def rho_at_quad = 0.0;
          for (int df = 0; df < ndf_w3; ++df) rho_at_quad = rho_at_quad + rho_e[df] * w3_basis(0, df, p);
          r_def theta_vd_at_quad = 0.0;
          for (int df = 0; df < ndf_wt; ++df) theta_vd_at_quad = theta_vd_at_quad + theta_vd_e[df] * wt_basis(0, df, p);
          // calc_exner_pointwise
          const r_def exner_pointwise =
              Kokkos::pow(rd * rho_at_quad * theta_vd_at_quad / p_zero, kappa / (1.0 - kappa));
          const r_def exner_at_quad = qr.wqp_h(qp1) * qr.wqp_v(qp2) * dj * exner_pointwise;
          for (int df = 0; df < ndf_w3; ++df) r_exner[df] = r_exner[df] + w3_basis(0, df, p) * exner_at_quad;
        }
      for (int df = 0; df < ndf_w3; ++df) {
        r_def s = 0.0;
        for (int df2 = 0; df2 < ndf_w3; ++df2) s = coords::matmul_step(s, m3_inv(k, df, df2), r_exner[df2]);
        exner(df, k) = s;
      }
    }
  }
};

}  // namespace lfric::kernels
