// The kernels behind the conservation diagnostics: ports of LFRic's
// compute_energetics_kernel_mod, compute_entropy_kernel_mod and
// compute_total_aam_kernel_mod, each a functor with the Fortran's metadata,
// run by psy::invoke from conservation.cpp. Basis arrays are indexed
// (component, df, point) with point = qp_h + qp_v * nqp_h, and arrive in
// meta_funcs order. The Fortran kernels also take geometry, topology,
// coord_system and scaled_radius; here `transform` stands in.
#pragma once

#include "infrastructure/kernel.hpp"
#include "science/coordinates.hpp"
#include "science/dynamics_kernels.hpp"
#include "science/fem_kernels.hpp"
#include "science/idealised.hpp"

namespace gungho_model::cons {

namespace psy = lfric::psy;
using lfric::PI;
using lfric::r_def;
using lfric::kernels::max_ndf_chi;

// cart2sphere_vector (coord_transform_mod), as written there.
LFRIC_KERNEL void cart2sphere_vector(const r_def x[3], const r_def c[3], r_def s[3]) {
  const r_def t = x[0] * x[0] + x[1] * x[1];
  const r_def r = psy::sqrt(t + x[2] * x[2]);
  s[0] = (-x[0 + 1] * c[0] + x[0] * c[1]) / t;
  s[1] = (-x[0] * x[2] * c[0] - x[1] * x[2] * c[1] + t * c[2]) / (r * r * psy::sqrt(t));
  s[2] = (x[0] * c[0] + x[1] * c[1] + x[2] * c[2]) / r;
  const r_def phi = 0.5 * PI - psy::acos(x[2] / r);
  s[0] = s[0] * r * psy::cos(phi);
  s[1] = s[1] * r;
}

LFRIC_KERNEL void cross_product(const r_def x[3], const r_def y[3], r_def z[3]) {
  z[0] = x[1] * y[2] - x[2] * y[1];
  z[1] = x[2] * y[0] - x[0] * y[2];
  z[2] = x[0] * y[1] - x[1] * y[0];
}

// MATMUL(jac, v) (gfortran's library: in-order fused multiply-adds on this machine).
LFRIC_KERNEL void matvec3(const r_def jac[3][3], const r_def v[3], r_def out[3]) {
  for (int i = 0; i < 3; ++i) {
    r_def s = 0.0;
    for (int j = 0; j < 3; ++j) s = lfric::coords::matmul_step(s, jac[i][j], v[j]);
    out[i] = s;
  }
}

// Port of compute_energetics_code: the kinetic (horizontal and vertical),
// potential, internal and moist internal energy of each cell, integrated at
// the quadrature points. The Fortran's cv is the scalar argument; the latent
// heats are constants of the kernel module.
// (lfric_apps gungho diagnostics/compute_energetics_kernel_mod.f90)
struct compute_energetics_kernel {
  static constexpr const char* name = "compute_energetics";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_WRITE, psy::W3),                         // kinetic_uv
                psy::field(psy::GH_REAL, psy::GH_WRITE, psy::W3),                         // kinetic_w
                psy::field(psy::GH_REAL, psy::GH_WRITE, psy::W3),                         // potential
                psy::field(psy::GH_REAL, psy::GH_WRITE, psy::W3),                         // internal
                psy::field(psy::GH_REAL, psy::GH_WRITE, psy::W3),                         // moist_int
                psy::field(psy::GH_REAL, psy::GH_READ, psy::W2),                          // u
                psy::field(psy::GH_REAL, psy::GH_READ, psy::W3),                          // rho
                psy::field(psy::GH_REAL, psy::GH_READ, psy::W3),                          // exner
                psy::field(psy::GH_REAL, psy::GH_READ, psy::Wtheta),                      // theta
                psy::field_vector<6>(psy::GH_REAL, psy::GH_READ, psy::Wtheta),            // mr
                psy::field(psy::GH_REAL, psy::GH_READ, psy::W3),                          // phi
                psy::field_vector<3>(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(9)),      // chi
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(3)),  // panel_id
                psy::scalar(psy::GH_REAL, psy::GH_READ));                                 // cv
  static constexpr auto meta_funcs =
      psy::funcs(psy::func(psy::W2, psy::GH_BASIS), psy::func(psy::W3, psy::GH_BASIS),
                 psy::func(psy::Wtheta, psy::GH_BASIS), psy::func(psy::ANY_SPACE(9), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = psy::CELL_COLUMN;
  static constexpr r_def Lv = 2.501e6, Lf = 0.334e6;  // latent heats of condensation and fusion
  // Positions in the mixing ratios: vapour, cloud liquid, rain, snow, graupel, cloud ice.
  static constexpr int imr_cl = 1, imr_r = 2, imr_s = 3, imr_g = 4, imr_ci = 5;
  lfric::coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& kinetic_uv, const psy::out<>& kinetic_w,
                               const psy::out<>& potential, const psy::out<>& internal, const psy::out<>& moist_int,
                               const psy::in<>& u, const psy::in<>& rho, const psy::in<>& exner,
                               const psy::in<>& theta, const psy::in_vector<6>& mr, const psy::in<>& phi,
                               const psy::in_vector<3>& chi, const psy::in<>& panel_id, const r_def cv,
                               const psy::Basis& w2_basis, const psy::Basis& w3_basis, const psy::Basis& wtheta_basis,
                               const psy::Basis& chi_basis, const psy::Basis& chi_diff_basis,
                               const psy::Quadrature& qr) const {
    const int ndf_w3 = rho.ndf(), ndf_w2 = u.ndf(), ndf_wtheta = theta.ndf(), ndf_chi = chi.ndf();
    const int nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[max_ndf_chi], chi2_e[max_ndf_chi], chi3_e[max_ndf_chi];
    r_def rho_e[12], exner_e[12], phi_e[12], kinetic_uv_e[12], kinetic_w_e[12], potential_e[12], internal_e[12],
        moist_e[12];
    r_def u_e[36], theta_e[12], mr_cl_e[12], mr_r_e[12], mr_ci_e[12], mr_s_e[12], mr_g_e[12];
    r_def uv_at_quad[3] = {0.0, 0.0, 0.0}, w_at_quad[3] = {0.0, 0.0, 0.0};
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
      }
      r_def jac[3][3], dj_p[64];
      r_def jacs[64][3][3];
      for (int p = 0; p < nqp_h * nqp_v; ++p) {
        lfric::coords::quadrature_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, chi_basis,
                                                      chi_diff_basis, p, jac, dj_p[p]);
        for (int i = 0; i < 3; ++i)
          for (int j = 0; j < 3; ++j) jacs[p][i][j] = jac[i][j];
      }
      for (int df = 0; df < ndf_w3; ++df) phi_e[df] = phi(df, k);
      for (int df = 0; df < ndf_wtheta; ++df) {
        theta_e[df] = theta(df, k);
        mr_cl_e[df] = mr(imr_cl, df, k);
        mr_r_e[df] = mr(imr_r, df, k);
        mr_ci_e[df] = mr(imr_ci, df, k);
        mr_s_e[df] = mr(imr_s, df, k);
        mr_g_e[df] = mr(imr_g, df, k);
      }
      for (int df = 0; df < ndf_w3; ++df) {
        rho_e[df] = rho(df, k);
        exner_e[df] = exner(df, k);
        kinetic_uv_e[df] = 0.0;
        kinetic_w_e[df] = 0.0;
        potential_e[df] = 0.0;
        internal_e[df] = 0.0;
        moist_e[df] = 0.0;
      }
      for (int df = 0; df < ndf_w2; ++df) u_e[df] = u(df, k);
      for (int qp2 = 0; qp2 < nqp_v; ++qp2)
        for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
          const int p = qp1 + qp2 * nqp_h;
          const r_def dj = dj_p[p];
          r_def rho_at_quad = 0.0, exner_at_quad = 0.0;
          for (int df = 0; df < ndf_w3; ++df) {
            rho_at_quad = rho_at_quad + rho_e[df] * w3_basis(0, df, p);
            exner_at_quad = exner_at_quad + exner_e[df] * w3_basis(0, df, p);
          }
          r_def theta_at_quad = 0.0, mr_l_at_quad = 0.0, mr_i_at_quad = 0.0, phi_at_quad = 0.0;
          for (int df = 0; df < ndf_w3; ++df) phi_at_quad = phi_at_quad + phi_e[df] * w3_basis(0, df, p);
          for (int df = 0; df < ndf_wtheta; ++df) {
            theta_at_quad = theta_at_quad + theta_e[df] * wtheta_basis(0, df, p);
            mr_l_at_quad = mr_l_at_quad + (mr_cl_e[df] + mr_r_e[df]) * wtheta_basis(0, df, p);
            mr_i_at_quad = mr_i_at_quad + (mr_ci_e[df] + mr_s_e[df] + mr_g_e[df]) * wtheta_basis(0, df, p);
          }
          const r_def temperature_term = cv * exner_at_quad * theta_at_quad;
          const r_def moisture_term = -(Lv * mr_l_at_quad + (Lv + Lf) * mr_i_at_quad);
          r_def u_at_quad[3] = {0.0, 0.0, 0.0};
          for (int df = 0; df < ndf_w2; ++df)
            for (int i = 0; i < 3; ++i) u_at_quad[i] = u_at_quad[i] + u_e[df] * w2_basis(i, df, p);
          uv_at_quad[0] = u_at_quad[0];
          uv_at_quad[1] = u_at_quad[1];
          w_at_quad[2] = u_at_quad[2];
          r_def juv[3], jw[3];
          matvec3(jacs[p], uv_at_quad, juv);
          matvec3(jacs[p], w_at_quad, jw);
          const r_def dot_uv = juv[0] * juv[0] + juv[1] * juv[1] + juv[2] * juv[2];
          const r_def dot_w = jw[0] * jw[0] + jw[1] * jw[1] + jw[2] * jw[2];
          const r_def ke_uv_term = 0.5 * dot_uv / (dj * dj);
          const r_def ke_w_term = 0.5 * dot_w / (dj * dj);
          for (int df = 0; df < ndf_w3; ++df) {
            const r_def weight = qr.wqp_h(qp1) * qr.wqp_v(qp2) * rho_at_quad * dj;
            kinetic_uv_e[df] = kinetic_uv_e[df] + weight * ke_uv_term;
            kinetic_w_e[df] = kinetic_w_e[df] + weight * ke_w_term;
            potential_e[df] = potential_e[df] + weight * phi_at_quad;
            internal_e[df] = internal_e[df] + weight * temperature_term;
            moist_e[df] = moist_e[df] + weight * moisture_term;
          }
        }
      for (int df = 0; df < ndf_w3; ++df) {
        kinetic_uv(df, k) = kinetic_uv_e[df];
        kinetic_w(df, k) = kinetic_w_e[df];
        potential(df, k) = potential_e[df];
        internal(df, k) = internal_e[df];
        moist_int(df, k) = moist_e[df];
      }
    }
  }
};

// Port of compute_entropy_code: the dry physical entropy rho log(theta) and
// dynamic entropy rho theta^2 / 2 of each cell.
// (lfric_apps gungho diagnostics/compute_entropy_kernel_mod.F90)
struct compute_entropy_kernel {
  static constexpr const char* name = "compute_entropy";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_WRITE, psy::W3),                         // e_phys_dry
                psy::field(psy::GH_REAL, psy::GH_WRITE, psy::W3),                         // e_dyn_dry
                psy::field(psy::GH_REAL, psy::GH_READ, psy::W3),                          // rho
                psy::field(psy::GH_REAL, psy::GH_READ, psy::Wtheta),                      // theta
                psy::field_vector<3>(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(9)),      // chi
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(3))); // panel_id
  static constexpr auto meta_funcs =
      psy::funcs(psy::func(psy::W3, psy::GH_BASIS), psy::func(psy::Wtheta, psy::GH_BASIS),
                 psy::func(psy::ANY_SPACE(9), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = psy::CELL_COLUMN;
  lfric::coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& e_phys_dry, const psy::out<>& e_dyn_dry,
                               const psy::in<>& rho, const psy::in<>& theta, const psy::in_vector<3>& chi,
                               const psy::in<>& panel_id, const psy::Basis& w3_basis, const psy::Basis& wtheta_basis,
                               const psy::Basis& chi_basis, const psy::Basis& chi_diff_basis,
                               const psy::Quadrature& qr) const {
    const int ndf_w3 = rho.ndf(), ndf_wtheta = theta.ndf(), ndf_chi = chi.ndf();
    const int nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[max_ndf_chi], chi2_e[max_ndf_chi], chi3_e[max_ndf_chi];
    r_def rho_e[12], theta_e[12], e_phys_dry_e[12], e_dyn_dry_e[12];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
      }
      for (int df = 0; df < ndf_wtheta; ++df) theta_e[df] = theta(df, k);
      for (int df = 0; df < ndf_w3; ++df) {
        rho_e[df] = rho(df, k);
        e_phys_dry_e[df] = 0.0;
        e_dyn_dry_e[df] = 0.0;
      }
      for (int qp2 = 0; qp2 < nqp_v; ++qp2)
        for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
          const int p = qp1 + qp2 * nqp_h;
          r_def jac[3][3], dj;
          lfric::coords::quadrature_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, chi_basis,
                                                        chi_diff_basis, p, jac, dj);
          r_def rho_at_quad = 0.0;
          for (int df = 0; df < ndf_w3; ++df) rho_at_quad = rho_at_quad + rho_e[df] * w3_basis(0, df, p);
          r_def theta_at_quad = 0.0;
          for (int df = 0; df < ndf_wtheta; ++df) theta_at_quad = theta_at_quad + theta_e[df] * wtheta_basis(0, df, p);
          const r_def e_phys_dry_term = rho_at_quad * psy::log(theta_at_quad);
          const r_def e_dyn_dry_term = 0.5 * rho_at_quad * theta_at_quad * theta_at_quad;
          for (int df = 0; df < ndf_w3; ++df) {
            const r_def weight = qr.wqp_h(qp1) * qr.wqp_v(qp2) * rho_at_quad * dj;
            e_phys_dry_e[df] = e_phys_dry_e[df] + weight * e_phys_dry_term;
            e_dyn_dry_e[df] = e_dyn_dry_e[df] + weight * e_dyn_dry_term;
          }
        }
      for (int df = 0; df < ndf_w3; ++df) {
        e_phys_dry(df, k) = e_phys_dry_e[df];
        e_dyn_dry(df, k) = e_dyn_dry_e[df];
      }
    }
  }
};

// Port of compute_total_aam_code: the axial angular momentum of each cell,
// from the wind relative to the rotating planet and the planet's own rotation.
// (lfric_apps gungho diagnostics/compute_total_aam_kernel_mod.F90)
struct compute_total_aam_kernel {
  static constexpr const char* name = "compute_total_aam";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_WRITE, psy::W3),                         // aam
                psy::field(psy::GH_REAL, psy::GH_READ, psy::W2),                          // u
                psy::field(psy::GH_REAL, psy::GH_READ, psy::W3),                          // rho
                psy::field_vector<3>(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(9)),      // chi
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(3)),  // panel_id
                psy::scalar(psy::GH_REAL, psy::GH_READ));                                 // omega
  static constexpr auto meta_funcs =
      psy::funcs(psy::func(psy::W2, psy::GH_BASIS), psy::func(psy::W3, psy::GH_BASIS),
                 psy::func(psy::ANY_SPACE(9), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = psy::CELL_COLUMN;
  lfric::coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& aam, const psy::in<>& u,
                               const psy::in<>& rho, const psy::in_vector<3>& chi, const psy::in<>& panel_id,
                               const r_def omega, const psy::Basis& w2_basis, const psy::Basis& w3_basis,
                               const psy::Basis& chi_basis, const psy::Basis& chi_diff_basis,
                               const psy::Quadrature& qr) const {
    const int ndf_w3 = rho.ndf(), ndf_w2 = u.ndf(), ndf_chi = chi.ndf();
    const int nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    const int ipanel = static_cast<int>(panel_id(0, 0));
    const r_def radius = transform.scaled_radius;
    r_def chi1_e[max_ndf_chi], chi2_e[max_ndf_chi], chi3_e[max_ndf_chi];
    r_def rho_e[12], aam_e[12], u_e[36];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
      }
      for (int df = 0; df < ndf_w3; ++df) {
        rho_e[df] = rho(df, k);
        aam_e[df] = 0.0;
      }
      for (int df = 0; df < ndf_w2; ++df) u_e[df] = u(df, k);
      for (int qp2 = 0; qp2 < nqp_v; ++qp2)
        for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
          const int p = qp1 + qp2 * nqp_h;
          r_def jac[3][3], dj;
          lfric::coords::quadrature_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, chi_basis,
                                                        chi_diff_basis, p, jac, dj);
          r_def x1 = 0.0, x2 = 0.0, x3 = 0.0;
          for (int df = 0; df < ndf_chi; ++df) {
            x1 = x1 + chi1_e[df] * chi_basis(0, df, p);
            x2 = x2 + chi2_e[df] * chi_basis(0, df, p);
            x3 = x3 + chi3_e[df] * chi_basis(0, df, p);
          }
          r_def x_vec[3], lon, lat, r;
          lfric::coords::chi2xyz(transform, x1, x2, x3, ipanel, x_vec[0], x_vec[1], x_vec[2]);
          lfric::kernels::chi2llr(transform, x1, x2, x3, ipanel, lon, lat, r);
          const r_def z_hat[3] = {0.0, 0.0, 1.0};
          r_def r_vec[3], z_hat_s[3];
          cart2sphere_vector(x_vec, x_vec, r_vec);
          cart2sphere_vector(x_vec, z_hat, z_hat_s);
          const r_def omega_vec[3] = {0.0, omega * psy::cos(lat), omega * psy::sin(lat)};
          r_def rho_at_quad = 0.0;
          for (int df = 0; df < ndf_w3; ++df) rho_at_quad = rho_at_quad + rho_e[df] * w3_basis(0, df, p);
          r_def u_at_quad[3] = {0.0, 0.0, 0.0};
          for (int df = 0; df < ndf_w2; ++df)
            for (int i = 0; i < 3; ++i) u_at_quad[i] = u_at_quad[i] + u_e[df] * w2_basis(i, df, p);
          r_def j_u[3], s_ju[3], om_r[3], u_vec[3], am[3];
          matvec3(jac, u_at_quad, j_u);
          cart2sphere_vector(x_vec, j_u, s_ju);
          cross_product(omega_vec, r_vec, om_r);
          for (int i = 0; i < 3; ++i) u_vec[i] = s_ju[i] + om_r[i] * dj;
          cross_product(r_vec, u_vec, am);
          for (int df = 0; df < ndf_w3; ++df) {
            const r_def dot_am = z_hat_s[0] * am[0] + z_hat_s[1] * am[1] + z_hat_s[2] * am[2];
            aam_e[df] = aam_e[df] + qr.wqp_h(qp1) * qr.wqp_v(qp2) * rho_at_quad * dot_am;
          }
        }
      for (int df = 0; df < ndf_w3; ++df) aam(df, k) = aam_e[df];
    }
  }
};

}  // namespace gungho_model::cons
