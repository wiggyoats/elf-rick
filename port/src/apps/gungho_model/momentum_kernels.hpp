// The momentum-equation kernels of the vector-invariant formulation: ports of
// LFRic's kinetic_energy_gradient_kernel_mod and vorticity_advection_kernel_mod,
// each a functor with the Fortran's metadata, run by psy::invoke from
// momentum.cpp. Basis arrays are indexed (component, df, point) with
// point = qp_h + qp_v * nqp_h. The Fortran kernels also take geometry,
// topology, coord_system and scaled_radius; here `transform` stands in.
#pragma once

#include "infrastructure/kernel.hpp"
#include "science/coordinates.hpp"
#include "science/fem_kernels.hpp"

namespace gungho_model::mom {

namespace psy = lfric::psy;

using lfric::r_def;
using lfric::kernels::max_ndf_chi;
using lfric::kernels::max_ndf_vector;

// Port of kinetic_energy_gradient_code: r_u += integral of K div(v) for each
// W2 test function v, with K = |u|^2 / 2.
// (lfric_apps gungho core_dynamics/kinetic_energy_gradient_kernel_mod.F90)
struct kinetic_energy_gradient_kernel {
  static constexpr const char* name = "kinetic_energy_gradient";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_INC, psy::W2),                                // r_u
                psy::field(psy::GH_REAL, psy::GH_READ, psy::W2),                               // u
                psy::field_vector<3>(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(9)),           // chi
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(3)));      // panel_id
  static constexpr auto meta_funcs = psy::funcs(psy::func(psy::W2, psy::GH_BASIS, psy::GH_DIFF_BASIS),
                                                psy::func(psy::ANY_SPACE(9), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = psy::CELL_COLUMN;
  lfric::coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& r_u, const psy::in<>& u,
                               const psy::in_vector<3>& chi, const psy::in<>& panel_id, const psy::Basis& basis_w2,
                               const psy::Basis& diff_basis_w2, const psy::Basis& basis_chi,
                               const psy::Basis& diff_basis_chi, const psy::Quadrature& qr) const {
    const int ndf_w2 = u.ndf(), ndf_chi = chi.ndf(), nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[max_ndf_chi], chi2_e[max_ndf_chi], chi3_e[max_ndf_chi];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
      }
      r_def u_e[max_ndf_vector], ru_e[max_ndf_vector];
      for (int df = 0; df < ndf_w2; ++df) {
        u_e[df] = u(df, k);
        ru_e[df] = 0.0;
      }
      for (int qp2 = 0; qp2 < nqp_v; ++qp2)
        for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
          const int p = qp1 + qp2 * nqp_h;
          r_def jac[3][3], dj;
          lfric::coords::quadrature_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                                        diff_basis_chi, p, jac, dj);
          r_def uq[3] = {0.0, 0.0, 0.0};
          for (int df = 0; df < ndf_w2; ++df)
            for (int i = 0; i < 3; ++i) uq[i] = uq[i] + u_e[df] * basis_w2(i, df, p);
          r_def ju[3];
          for (int i = 0; i < 3; ++i) {
            r_def s = 0.0;
            for (int j = 0; j < 3; ++j) s = lfric::coords::matmul_step(s, jac[i][j], uq[j]);
            ju[i] = s;
          }
          r_def dot = 0.0;
          for (int i = 0; i < 3; ++i) dot = dot + ju[i] * ju[i];
          const r_def ke = 0.5 * dot / (dj * dj);
          for (int df = 0; df < ndf_w2; ++df) {
            const r_def dv = diff_basis_w2(0, df, p);
            ru_e[df] = ru_e[df] + qr.wqp_h(qp1) * qr.wqp_v(qp2) * dv * ke;
          }
        }
      for (int df = 0; df < ndf_w2; ++df) r_u(df, k) = r_u(df, k) + ru_e[df];
    }
  }
};

// Port of vorticity_advection_code: r_u -= integral of v . (J^-1 J^-T xi) x u
// for each W2 test function v.
// (lfric_apps gungho transport/common/vorticity_advection_kernel_mod.F90)
struct vorticity_advection_kernel {
  static constexpr const char* name = "vorticity_advection";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_INC, psy::W2),                                // r_u
                psy::field(psy::GH_REAL, psy::GH_READ, psy::W2),                               // u
                psy::field(psy::GH_REAL, psy::GH_READ, psy::W1),                               // xi
                psy::field_vector<3>(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(9)),           // chi
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(3)));      // panel_id
  static constexpr auto meta_funcs = psy::funcs(psy::func(psy::W2, psy::GH_BASIS), psy::func(psy::W1, psy::GH_BASIS),
                                                psy::func(psy::ANY_SPACE(9), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = psy::CELL_COLUMN;
  lfric::coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& r_u, const psy::in<>& u,
                               const psy::in<>& xi, const psy::in_vector<3>& chi, const psy::in<>& panel_id,
                               const psy::Basis& basis_w2, const psy::Basis& basis_w1, const psy::Basis& basis_chi,
                               const psy::Basis& diff_basis_chi, const psy::Quadrature& qr) const {
    const int ndf_w2 = u.ndf(), ndf_w1 = xi.ndf(), ndf_chi = chi.ndf(), nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[max_ndf_chi], chi2_e[max_ndf_chi], chi3_e[max_ndf_chi];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
      }
      for (int qp2 = 0; qp2 < nqp_v; ++qp2)
        for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
          const int p = qp1 + qp2 * nqp_h;
          r_def vq[3] = {0.0, 0.0, 0.0};
          for (int df = 0; df < ndf_w1; ++df)
            for (int i = 0; i < 3; ++i) vq[i] = vq[i] + xi(df, k) * basis_w1(i, df, p);
          r_def jac[3][3], dj;
          lfric::coords::pointwise_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                                       diff_basis_chi, p, jac, dj);
          // pointwise_coordinate_jacobian_inverse
          const r_def idj = 1.0 / dj;
          r_def ji[3][3];
          ji[0][0] = (jac[1][1] * jac[2][2] - jac[1][2] * jac[2][1]) * idj;
          ji[0][1] = -(jac[0][1] * jac[2][2] - jac[0][2] * jac[2][1]) * idj;
          ji[0][2] = (jac[0][1] * jac[1][2] - jac[0][2] * jac[1][1]) * idj;
          ji[1][0] = -(jac[1][0] * jac[2][2] - jac[1][2] * jac[2][0]) * idj;
          ji[1][1] = (jac[0][0] * jac[2][2] - jac[0][2] * jac[2][0]) * idj;
          ji[1][2] = -(jac[0][0] * jac[1][2] - jac[0][2] * jac[1][0]) * idj;
          ji[2][0] = (jac[1][0] * jac[2][1] - jac[1][1] * jac[2][0]) * idj;
          ji[2][1] = -(jac[0][0] * jac[2][1] - jac[0][1] * jac[2][0]) * idj;
          ji[2][2] = (jac[0][0] * jac[1][1] - jac[0][1] * jac[1][0]) * idj;
          // jac = MATMUL(jac_inv, TRANSPOSE(jac_inv))
          r_def m[3][3];
          for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
              r_def s = 0.0;
              for (int l = 0; l < 3; ++l) s = lfric::coords::matmul_step(s, ji[i][l], ji[j][l]);
              m[i][j] = s;
            }
          const r_def w = qr.wqp_h(qp1) * qr.wqp_v(qp2);
          r_def jv[3];
          for (int i = 0; i < 3; ++i) {
            r_def s = 0.0;
            for (int j = 0; j < 3; ++j) s = lfric::coords::matmul_step(s, m[i][j], vq[j]);
            jv[i] = w * s;
          }
          r_def uq[3] = {0.0, 0.0, 0.0};
          for (int df = 0; df < ndf_w2; ++df)
            for (int i = 0; i < 3; ++i) uq[i] = uq[i] + u(df, k) * basis_w2(i, df, p);
          const r_def term[3] = {jv[1] * uq[2] - jv[2] * uq[1], jv[2] * uq[0] - jv[0] * uq[2],
                                 jv[0] * uq[1] - jv[1] * uq[0]};
          for (int df = 0; df < ndf_w2; ++df) {
            r_def dot = 0.0;
            for (int i = 0; i < 3; ++i) dot = dot + basis_w2(i, df, p) * term[i];
            r_u(df, k) = r_u(df, k) - dot;
          }
        }
    }
  }
};

}  // namespace gungho_model::mom
