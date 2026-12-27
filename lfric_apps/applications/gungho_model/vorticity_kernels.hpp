// The kernels of the vorticity and potential vorticity diagnostics beyond those the dynamics has (vorticity_diags.cpp): w2_to_w1_projection_kernel_mod,
// sci_gp_vector_rhs_kernel_mod on the sphere and for a W1 field, and compute_total_pv_kernel_mod. Each is a functor with the Fortran's metadata, run by
// psy::invoke; `transform` stands in for the scalars geometry, topology, coord_system and scaled_radius.
#pragma once

#include "applications/gungho_model/conservation_kernels.hpp"
#include "applications/gungho_model/start_dump_kernels.hpp"
#include "infrastructure/kernel.hpp"
#include "components/science/coordinates.hpp"
#include "components/science/fem_kernels.hpp"
#include "components/science/kernels.hpp"

namespace gungho_model::vort_k {

using lfric::r_def;
namespace psy = lfric::psy;
using lfric::kernels::max_ndf_chi;
using psy::ANY_DISCONTINUOUS_SPACE;
using psy::ANY_SPACE;
using psy::GH_BASIS;
using psy::GH_DIFF_BASIS;
using psy::GH_INC;
using psy::GH_READ;
using psy::GH_REAL;
using psy::GH_WRITE;
using psy::W0;
using psy::W1;
using psy::W2;
using psy::W3;
using psy::field;

// MATMUL(TRANSPOSE(jac_inv), v)
LFRIC_KERNEL void transposed_times(const r_def jac_inv[3][3], const r_def v[3], r_def out[3]) {
  for (int i = 0; i < 3; ++i)
    out[i] = lfric::coords::matmul_transposed_dot<r_def>(3, [&](const int j) { return jac_inv[j][i]; }, [&](const int j) { return v[j]; });
}

// w2_to_w1_projection_code: the right-hand side, in reference space, of the projection of a W2 field onto W1
struct w2_to_w1_projection_kernel {
  static constexpr const char* name = "w2_to_w1_projection";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, W1),     // v_w1
                                              field(GH_REAL, GH_READ, W2));   // u_w2
  static constexpr auto meta_funcs = psy::funcs(psy::func(W1, GH_BASIS), psy::func(W2, GH_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = psy::CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& v_w1, const psy::in<>& u_w2, const psy::Basis& basis_w1,
                               const psy::Basis& basis_w2, const psy::Quadrature& qr) const {
    const int ndf1 = v_w1.ndf(), ndf2 = u_w2.ndf();
    for (int k = 0; k < col.nlayers; ++k)
      for (int qp2 = 0; qp2 < qr.nqp_v; ++qp2)
        for (int qp1 = 0; qp1 < qr.nqp_h; ++qp1) {
          const int p = qp1 + qp2 * qr.nqp_h;
          r_def wind[3] = {0.0, 0.0, 0.0};
          for (int df2 = 0; df2 < ndf2; ++df2)
            for (int i = 0; i < 3; ++i) wind[i] = wind[i] + basis_w2(i, df2, p) * u_w2(df2, k);
          for (int df1 = 0; df1 < ndf1; ++df1) {
            r_def dot = 0.0;
            for (int i = 0; i < 3; ++i) dot = dot + basis_w1(i, df1, p) * wind[i];
            const r_def vu = qr.wqp_h(qp1) * qr.wqp_v(qp2) * dot;
            v_w1(df1, k) = v_w1(df1, k) + vu;
          }
        }
  }
};

// gp_vector_rhs_code: the physical components of a W2 or W1 field (the w2_field, which only gives the number of dofs, tells them apart), projected.
// On a sphere (longitude, latitude, radius) components. forcing::gp_vector_rhs_kernel is the planar W2 case.
struct gp_vector_rhs_kernel {
  static constexpr const char* name = "gp_vector_rhs";
  static constexpr auto meta_args = psy::args(psy::field_vector<3>(GH_REAL, GH_INC, ANY_SPACE(1)),    // rhs
                                              field(GH_REAL, GH_READ, ANY_SPACE(2)),                  // field
                                              psy::field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),   // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),    // panel_id
                                              field(GH_REAL, GH_READ, W2));                           // w2_field
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(1), GH_BASIS), psy::func(ANY_SPACE(2), GH_BASIS),
                                                psy::func(ANY_SPACE(9), GH_BASIS, GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = psy::CELL_COLUMN;
  lfric::coords::ChiTransform transform;
  bool spherical;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout_vector<3>& rhs, const psy::in<>& f, const psy::in_vector<3>& chi,
                               const psy::in<>& panel_id, const psy::in<>& w2_field, const psy::Basis& basis, const psy::Basis& f_basis,
                               const psy::Basis& basis_chi, const psy::Basis& diff_basis_chi, const psy::Quadrature& qr) const {
    const int ndf = rhs.ndf(), ndf_f = f.ndf(), ndf_chi = chi.ndf(), nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    const int ipanel = static_cast<int>(panel_id(0, 0));
    const bool hdiv = ndf_f == w2_field.ndf();
    r_def chi1_e[max_ndf_chi], chi2_e[max_ndf_chi], chi3_e[max_ndf_chi];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
      }
      for (int df = 0; df < ndf; ++df)
        for (int qp2 = 0; qp2 < nqp_v; ++qp2)
          for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
            const int p = qp1 + qp2 * nqp_h;
            r_def jac[3][3], dj;
            lfric::coords::quadrature_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi, diff_basis_chi, p, jac, dj);
            r_def u_at_quad[3] = {0.0, 0.0, 0.0};
            for (int df2 = 0; df2 < ndf_f; ++df2)
              for (int i = 0; i < 3; ++i) u_at_quad[i] = u_at_quad[i] + f_basis(i, df2, p) * f(df2, k);
            r_def u_cart[3], u_physical[3];
            if (hdiv) {  // MATMUL(jacobian, u) / dj
              for (int i = 0; i < 3; ++i) {
                r_def s = 0.0;
                for (int j = 0; j < 3; ++j) s = lfric::coords::matmul_step(s, jac[i][j], u_at_quad[j]);
                u_cart[i] = s / dj;
              }
            } else {
              r_def jac_inv[3][3];
              lfric::kernels::matrix_invert_3x3(jac, jac_inv);
              transposed_times(jac_inv, u_at_quad, u_cart);
            }
            if (spherical) {
              r_def coords[3] = {0.0, 0.0, 0.0}, x_at_quad[3];
              for (int df2 = 0; df2 < ndf_chi; ++df2) {
                coords[0] = coords[0] + chi1_e[df2] * basis_chi(0, df2, p);
                coords[1] = coords[1] + chi2_e[df2] * basis_chi(0, df2, p);
                coords[2] = coords[2] + chi3_e[df2] * basis_chi(0, df2, p);
              }
              lfric::coords::chi2xyz(transform, coords[0], coords[1], coords[2], ipanel, x_at_quad[0], x_at_quad[1], x_at_quad[2]);
              cons::cart2sphere_vector(x_at_quad, u_cart, u_physical);
            } else {
              for (int i = 0; i < 3; ++i) u_physical[i] = u_cart[i];
            }
            const r_def integrand = qr.wqp_h(qp1) * qr.wqp_v(qp2) * basis(0, df, p) * dj;
            for (int i = 0; i < 3; ++i) rhs(i, df, k) = rhs(i, df, k) + integrand * u_physical[i];
          }
    }
  }
};

// compute_total_pv_code: the projection onto W3 of (xi + 2 Omega) . grad(theta) / rho, but for the inverse mass matrix
struct compute_total_pv_kernel {
  static constexpr const char* name = "compute_total_pv";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),                           // pv
                                              field(GH_REAL, GH_READ, W1),                            // xi
                                              field(GH_REAL, GH_READ, W0),                            // theta
                                              field(GH_REAL, GH_READ, W3),                            // rho
                                              psy::field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),   // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),    // panel_id
                                              psy::scalar(GH_REAL, GH_READ),                          // omega
                                              psy::scalar(GH_REAL, GH_READ));                         // f_lat
  static constexpr auto meta_funcs = psy::funcs(psy::func(W3, GH_BASIS), psy::func(W1, GH_BASIS), psy::func(W0, GH_DIFF_BASIS),
                                                psy::func(ANY_SPACE(9), GH_BASIS, GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = psy::CELL_COLUMN;
  lfric::coords::ChiTransform transform;
  bool spherical;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& pv, const psy::in<>& xi, const psy::in<>& theta, const psy::in<>& rho,
                               const psy::in_vector<3>& chi, const psy::in<>& panel_id, const r_def omega, const r_def f_lat,
                               const psy::Basis& w3_basis, const psy::Basis& w1_basis, const psy::Basis& w0_diff_basis, const psy::Basis& basis_chi,
                               const psy::Basis& diff_basis_chi, const psy::Quadrature& qr) const {
    const int ndf_w3 = pv.ndf(), ndf_w1 = xi.ndf(), ndf_w0 = theta.ndf(), ndf_chi = chi.ndf(), nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[max_ndf_chi], chi2_e[max_ndf_chi], chi3_e[max_ndf_chi];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
      }
      r_def pv_e[lfric::kernels::max_ndf_local];
      for (int df = 0; df < ndf_w3; ++df) pv_e[df] = 0.0;
      for (int qp2 = 0; qp2 < nqp_v; ++qp2)
        for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
          const int p = qp1 + qp2 * nqp_h;
          r_def jac[3][3], jac_inv[3][3], dj;
          lfric::coords::quadrature_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi, diff_basis_chi, p, jac, dj);
          lfric::kernels::matrix_invert_3x3(jac, jac_inv);
          r_def rotation_vector[3];
          if (spherical) {  // rotation_vector_sphere
            r_def c[3] = {0.0, 0.0, 0.0};
            for (int df = 0; df < ndf_chi; ++df) {
              c[0] = c[0] + chi1_e[df] * basis_chi(0, df, p);
              c[1] = c[1] + chi2_e[df] * basis_chi(0, df, p);
              c[2] = c[2] + chi3_e[df] * basis_chi(0, df, p);
            }
            r_def lon, lat, r;
            lfric::kernels::chi2llr(transform, c[0], c[1], c[2], ipanel, lon, lat, r);
            const r_def local[3] = {0.0, 2.0 * omega * lfric::dlibm::cos(lat), 2.0 * omega * lfric::dlibm::sin(lat)};
            lfric::kernels::sphere2cart_vector(local, lon, lat, rotation_vector);
          } else {  // rotation_vector_fplane
            rotation_vector[0] = 0.0;
            rotation_vector[1] = 2.0 * omega * lfric::dlibm::cos(f_lat);
            rotation_vector[2] = 2.0 * omega * lfric::dlibm::sin(f_lat);
          }
          r_def xi_at_quad[3] = {0.0, 0.0, 0.0}, grad_theta_at_quad[3] = {0.0, 0.0, 0.0}, rho_at_quad = 0.0;
          for (int df = 0; df < ndf_w1; ++df)
            for (int i = 0; i < 3; ++i) xi_at_quad[i] = xi_at_quad[i] + xi(df, k) * w1_basis(i, df, p);
          for (int df = 0; df < ndf_w0; ++df)
            for (int i = 0; i < 3; ++i) grad_theta_at_quad[i] = grad_theta_at_quad[i] + theta(df, k) * w0_diff_basis(i, df, p);
          for (int df = 0; df < ndf_w3; ++df) rho_at_quad = rho_at_quad + rho(df, k) * w3_basis(0, df, p);
          r_def xi_cart[3], grad_cart[3];
          transposed_times(jac_inv, xi_at_quad, xi_cart);
          transposed_times(jac_inv, grad_theta_at_quad, grad_cart);
          r_def dot = 0.0;
          for (int i = 0; i < 3; ++i) dot = dot + (xi_cart[i] + rotation_vector[i]) * grad_cart[i];
          const r_def pv_at_quad = qr.wqp_h(qp1) * qr.wqp_v(qp2) * dj * dot / rho_at_quad;
          for (int df = 0; df < ndf_w3; ++df) pv_e[df] = pv_e[df] + pv_at_quad * w3_basis(0, df, p);
        }
      for (int df = 0; df < ndf_w3; ++df) pv(df, k) = pv_e[df];
    }
  }
};

}  // namespace gungho_model::vort_k
