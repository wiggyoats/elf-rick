// Kernels of the semi-implicit solver's reference-state operators (the field-only
// ones; see si_operators.cpp): each a functor carrying the Fortran kernel's
// metadata, with an operator() for one column, run by psy::invoke. They are
// templated on the precision of the fields they work on, as the Fortran
// kernels are (the solver's are r_solver).
#pragma once

#include <Kokkos_Core.hpp>

#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"
#include "science/dynamics_kernels.hpp"
#include "science/coordinates.hpp"
#include "science/fem_kernels.hpp"
#include "science/idealised.hpp"
#include "science/kernels.hpp"

namespace gungho_model::siop {

using lfric::r_def;
namespace psy = lfric::psy;
using psy::ANY_DISCONTINUOUS_SPACE;
using psy::ANY_SPACE;
using psy::CELL_COLUMN;
using psy::GH_BASIS;
using psy::GH_DIFF_BASIS;
using psy::GH_EVALUATOR;
using psy::GH_LOGICAL;
using psy::GH_QUADRATURE_XYoZ;
using psy::GH_INC;
using psy::GH_INTEGER;
using psy::GH_READ;
using psy::GH_REAL;
using psy::GH_READWRITE;
using psy::GH_WRITE;
using psy::W2;
using psy::W3;
using psy::Wtheta;
using psy::field;
using psy::field_vector;
using psy::scalar;

// w2_normalisation_kernel: adds to each W2 dof one over the physical length
// of its basis function at its own node, shared between the cells that
// contain the dof. `transform` stands in for the kernel's geometry, topology,
// coord_system and scaled_radius scalars.
struct w2_normalisation_kernel {
  static constexpr const char* name = "w2_normalisation";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, W2),                                // normalisation
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),           // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),       // panel_id
                                              field(GH_REAL, GH_READ, W2));                              // w2_multiplicity
  static constexpr auto meta_funcs = psy::funcs(psy::func(W2, GH_BASIS), psy::func(ANY_SPACE(9), GH_BASIS, GH_DIFF_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& normalisation,
                               const psy::in_vector<3>& chi, const psy::in<>& panel_id,
                               const psy::in<>& w2_multiplicity, const psy::Basis& basis,
                               const psy::Basis& chi_basis, const psy::Basis& chi_diff_basis) const {
    namespace coords = lfric::coords;
    const int ndf = normalisation.ndf(), ndf_chi = chi.ndf();
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[lfric::kernels::max_ndf_chi], chi2_e[lfric::kernels::max_ndf_chi], chi3_e[lfric::kernels::max_ndf_chi];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
      }
      for (int df = 0; df < ndf; ++df) {
        r_def jac[3][3], dj;
        coords::pointwise_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, chi_basis,
                                              chi_diff_basis, df, jac, dj);
        // JTJ = MATMUL(TRANSPOSE(J), J) and Jv = MATMUL(JTJ, v): both are
        // summed in order with fused multiply-adds (measured).
        r_def jtj[3][3], jv[3];
        for (int a = 0; a < 3; ++a)
          for (int b = 0; b < 3; ++b) {
            r_def s = 0.0;
            for (int l = 0; l < 3; ++l) s = coords::matmul_step(s, jac[l][a], jac[l][b]);
            jtj[a][b] = s;
          }
        for (int a = 0; a < 3; ++a) {
          r_def s = 0.0;
          for (int b = 0; b < 3; ++b) s = coords::matmul_step(s, jtj[a][b], basis(b, df, df));
          jv[a] = s;
        }
        r_def dot = 0.0;
        for (int a = 0; a < 3; ++a) dot = dot + jv[a] * basis(a, df, df);
        const r_def norm = psy::sqrt(dot) / w2_multiplicity(df, k);
        normalisation(df, k) = normalisation(df, k) + norm;
      }
    }
  }
};

// sort_ref_kernel: makes a column of the reference potential temperature
// increase with height (an insertion sort).
template <class Real>
struct sort_ref_kernel {
  static constexpr const char* name = "sort_ref";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, Wtheta));
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<Real>& theta_ref) const {
    for (int k = 1; k <= col.nlayers; ++k) {
      const Real theta_k = theta_ref(0, k);
      int kcnt = k;
      while (theta_ref(0, kcnt - 1) > theta_k) {
        theta_ref(0, kcnt) = theta_ref(0, kcnt - 1);
        kcnt = kcnt - 1;
        if (kcnt == 0) break;
      }
      theta_ref(0, kcnt) = theta_k;
    }
  }
};

// mg_flux_kernel (used whenever l_multigrid is set): the reference density at
// each W2 node as half of each neighbouring cell's value, added.
template <class Real>
struct mg_flux_kernel {
  static constexpr const char* name = "mg_flux";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, W2),            // flux
                                              field(GH_REAL, GH_READ, ANY_SPACE(1)));  // q
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(1), GH_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<Real>& flux, const psy::in<Real>& q,
                               const psy::Basis& basis_q) const {
    for (int k = 0; k < col.nlayers; ++k)
      for (int df = 0; df < flux.ndf(); ++df) {
        Real q_at_node = 0;
        for (int df_q = 0; df_q < q.ndf(); ++df_q)
          q_at_node = q_at_node + q(df_q, k) * static_cast<Real>(basis_q(0, df_q, df));
        flux(df, k) = flux(df, k) + Real(0.5) * q_at_node;
      }
  }
};

// sample_flux_kernel: the flux of a field q at each W2 node, with the
// mean over the cells that share it (the reciprocal multiplicity).
template <class Real>
struct sample_flux_kernel {
  static constexpr const char* name = "sample_flux";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, W2),             // flux
                                              field(GH_REAL, GH_READ, W2),            // u
                                              field(GH_REAL, GH_READ, W2),            // rmultiplicity
                                              field(GH_REAL, GH_READ, ANY_SPACE(1)));  // q
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(1), GH_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<Real>& flux, const psy::in<Real>& u,
                               const psy::in<Real>& rmultiplicity, const psy::in<Real>& q,
                               const psy::Basis& basis_q) const {
    for (int k = 0; k < col.nlayers; ++k)
      for (int df = 0; df < flux.ndf(); ++df) {
        Real q_at_node = 0;
        for (int df_q = 0; df_q < q.ndf(); ++df_q)
          q_at_node = q_at_node + q(df_q, k) * static_cast<Real>(basis_q(0, df_q, df));
        flux(df, k) = flux(df, k) + u(df, k) * q_at_node * rmultiplicity(df, k);
      }
  }
};

// A basis array read in the kernel's own precision: the Fortran kernels convert
// their r_def basis arrays with real(basis, r_solver) before using them.
template <class Real>
struct BasisAs {
  psy::Basis basis;
  LFRIC_KERNEL Real operator()(const int d, const int df, const int p) const {
    return static_cast<Real>(basis(d, df, p));
  }
};

// sample_eos_operators_kernel: the equation of state linearised about the
// reference state, sampled at the W3 nodes.
template <class Real>
struct sample_eos_operators_kernel {
  static constexpr const char* name = "sample_eos_operators";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args = psy::args(psy::operator_(GH_REAL, GH_WRITE, W3, W3),       // m3exner
                                              psy::operator_(GH_REAL, GH_WRITE, W3, W3),       // m3rho
                                              psy::operator_(GH_REAL, GH_WRITE, W3, Wtheta),   // p3theta
                                              field(GH_REAL, GH_READ, W3),                     // exner
                                              field(GH_REAL, GH_READ, W3),                     // rho
                                              field(GH_REAL, GH_READ, Wtheta),                 // theta
                                              scalar(GH_REAL, GH_READ),                        // kappa
                                              scalar(GH_REAL, GH_READ),                        // rd
                                              scalar(GH_REAL, GH_READ));                       // p_zero
  static constexpr auto meta_funcs = psy::funcs(psy::func(W3, GH_BASIS), psy::func(Wtheta, GH_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<Real>& m3exner,
                               const psy::out_operator<Real>& m3rho, const psy::out_operator<Real>& p3theta,
                               const psy::in<Real>& exner, const psy::in<Real>& rho, const psy::in<Real>& theta,
                               const r_def& kappa, const r_def& rd, const r_def& p_zero, const psy::Basis& w3_basis,
                               const psy::Basis& wt_basis) const {
    const int ndf_w3 = exner.ndf(), ndf_wt = theta.ndf();
    const BasisAs<Real> basis_w3{w3_basis}, basis_wt{wt_basis};
    const Real p0_over_rd = static_cast<Real>(p_zero / rd);
    const Real onemk_over_k = static_cast<Real>((1.0 - kappa) / kappa);
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_w3; ++df) {
        for (int df3 = 0; df3 < ndf_w3; ++df3) {
          m3exner(k, df, df3) = 0;
          m3rho(k, df, df3) = 0;
        }
        for (int dft = 0; dft < ndf_wt; ++dft) p3theta(k, df, dft) = 0;
      }
      for (int df = 0; df < ndf_w3; ++df) {
        Real exner_cell = 0, rho_cell = 0, theta_cell = 0;
        for (int df3 = 0; df3 < ndf_w3; ++df3) {
          exner_cell = exner_cell + exner(df3, k) * basis_w3(0, df3, df);
          rho_cell = rho_cell + rho(df3, k) * basis_w3(0, df3, df);
        }
        for (int dft = 0; dft < ndf_wt; ++dft) theta_cell = theta_cell + theta(dft, k) * basis_wt(0, dft, df);
        for (int df3 = 0; df3 < ndf_w3; ++df3) {
          m3exner(k, df, df3) =
              m3exner(k, df, df3) + onemk_over_k *
                                        (p0_over_rd * psy::pow(exner_cell, onemk_over_k) / (rho_cell * theta_cell)) *
                                        basis_w3(0, df3, df) / exner_cell;
          m3rho(k, df, df3) = m3rho(k, df, df3) + basis_w3(0, df3, df) / rho_cell;
        }
        for (int dft = 0; dft < ndf_wt; ++dft)
          p3theta(k, df, dft) = p3theta(k, df, dft) + basis_wt(0, dft, df) / theta_cell;
      }
    }
  }
};

// project_eos_operators_kernel (lowest order, native coordinates): the
// linearised equation of state projected onto W3 with quadrature, in solver
// precision, times the inverse W3 mass matrix. `radius` and `planar` stand in
// for the kernel's coordinate-system scalars.
template <class Real>
struct project_eos_operators_kernel {
  static constexpr const char* name = "project_eos_operators";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args = psy::args(psy::operator_(GH_REAL, GH_WRITE, W3, W3),       // m3exner
                                              psy::operator_(GH_REAL, GH_WRITE, W3, W3),       // m3rho
                                              psy::operator_(GH_REAL, GH_WRITE, W3, Wtheta),   // p3theta
                                              psy::operator_(GH_REAL, GH_READ, W3, W3),        // m3_inv
                                              field(GH_REAL, GH_READ, W3),                     // exner
                                              field(GH_REAL, GH_READ, W3),                     // rho
                                              field(GH_REAL, GH_READ, Wtheta),                 // theta
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(1)), // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),  // panel_id
                                              scalar(GH_REAL, GH_READ),                        // kappa
                                              scalar(GH_REAL, GH_READ),                        // rd
                                              scalar(GH_REAL, GH_READ));                       // p_zero
  static constexpr auto meta_funcs = psy::funcs(psy::func(W3, GH_BASIS), psy::func(Wtheta, GH_BASIS),
                                                psy::func(ANY_SPACE(1), GH_BASIS, GH_DIFF_BASIS));
  static constexpr auto gh_shape = GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = CELL_COLUMN;
  Real radius;
  bool planar;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<Real>& m3exner,
                               const psy::out_operator<Real>& m3rho, const psy::out_operator<Real>& p3theta,
                               const psy::in_operator<Real>& m3_inv, const psy::in<Real>& exner,
                               const psy::in<Real>& rho, const psy::in<Real>& theta, const psy::in_vector<3>& chi,
                               const psy::in<>& panel_id, const r_def& kappa, const r_def& rd, const r_def& p_zero,
                               const psy::Basis& w3_basis, const psy::Basis& wt_basis, const psy::Basis& chi_basis,
                               const psy::Basis& chi_diff_basis, const psy::Quadrature& qr) const {
    namespace coords = lfric::coords;
    constexpr int M = lfric::kernels::max_ndf_local;
    const int ndf_w3 = exner.ndf(), ndf_wt = theta.ndf(), ndf_chi = chi.ndf(), nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    const BasisAs<Real> basis_w3{w3_basis}, basis_wt{wt_basis}, basis_chi{chi_basis}, diff_basis_chi{chi_diff_basis};
    const Real p0_over_rd = static_cast<Real>(p_zero / rd);
    const Real onemk_over_k = static_cast<Real>((1.0 - kappa) / kappa);
    const int ipanel = static_cast<int>(panel_id(0, 0));
    for (int k = 0; k < col.nlayers; ++k) {
      Real chi1[lfric::kernels::max_ndf_chi], chi2[lfric::kernels::max_ndf_chi], chi3[lfric::kernels::max_ndf_chi];
      for (int df = 0; df < ndf_chi; ++df) {
        chi1[df] = static_cast<Real>(chi(0, df, k));
        chi2[df] = static_cast<Real>(chi(1, df, k));
        chi3[df] = static_cast<Real>(chi(2, df, k));
      }
      Real m_ex[M][M], m_rh[M][M], p_th[M][M];
      for (int a = 0; a < ndf_w3; ++a) {
        for (int b = 0; b < ndf_w3; ++b) m_ex[a][b] = m_rh[a][b] = 0;
        for (int b = 0; b < ndf_wt; ++b) p_th[a][b] = 0;
      }
      for (int qp2 = 0; qp2 < nqp_v; ++qp2)
        for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
          const int p = qp1 + qp2 * nqp_h;
          Real jac[3][3], dj;
          coords::pointwise_coordinate_jacobian_r32(radius, ndf_chi, chi1, chi2, chi3, ipanel, basis_chi,
                                                    diff_basis_chi, p, jac, dj, planar);
          Real exner_quad = 0, rho_quad = 0;
          for (int df = 0; df < ndf_w3; ++df) {
            exner_quad = exner_quad + exner(df, k) * basis_w3(0, df, p);
            rho_quad = rho_quad + rho(df, k) * basis_w3(0, df, p);
          }
          Real theta_quad = 0;
          for (int dft = 0; dft < ndf_wt; ++dft) theta_quad = theta_quad + theta(dft, k) * basis_wt(0, dft, p);
          const Real wt_q = static_cast<Real>(qr.wqp_h(qp1) * qr.wqp_v(qp2)) * dj;
          const Real integrand1 =
              wt_q * onemk_over_k * (p0_over_rd * psy::pow(exner_quad, onemk_over_k) / (rho_quad * theta_quad)) /
              exner_quad;
          const Real integrand2 = wt_q / rho_quad;
          const Real integrand3 = wt_q / theta_quad;
          for (int df2 = 0; df2 < ndf_w3; ++df2)
            for (int df1 = 0; df1 < ndf_w3; ++df1) {
              m_ex[df1][df2] = m_ex[df1][df2] + integrand1 * basis_w3(0, df1, p) * basis_w3(0, df2, p);
              m_rh[df1][df2] = m_rh[df1][df2] + integrand2 * basis_w3(0, df1, p) * basis_w3(0, df2, p);
            }
          for (int df2 = 0; df2 < ndf_wt; ++df2)
            for (int df1 = 0; df1 < ndf_w3; ++df1)
              p_th[df1][df2] = p_th[df1][df2] + integrand3 * basis_w3(0, df1, p) * basis_wt(0, df2, p);
        }
      // MATMUL(m3_inv(ik,:,:), .) on array sections: the library's
      // column-update loop, each element's terms in order with fused
      // multiply-adds.
      const auto mm = [&](const Real (*b)[M], const int ncol, const auto& out) {
        for (int a = 0; a < ndf_w3; ++a)
          for (int c = 0; c < ncol; ++c) {
            Real sum = 0;
            for (int l = 0; l < ndf_w3; ++l) sum = coords::matmul_step(sum, m3_inv(k, a, l), b[l][c]);
            out(a, c) = sum;
          }
      };
      mm(p_th, ndf_wt, [&](int a, int c) -> Real& { return p3theta(k, a, c); });
      mm(m_ex, ndf_w3, [&](int a, int c) -> Real& { return m3exner(k, a, c); });
      mm(m_rh, ndf_w3, [&](int a, int c) -> Real& { return m3rho(k, a, c); });
    }
  }
};


// The vertical W2 dofs at any order (the weighted_proj_*v kernels' selection):
// the w volume dofs and the bottom and top face dofs.
struct VerticalW2 {
  int h_vol = 0, vol = 0, w2h_plus_v_vol = 0;
  LFRIC_KERNEL VerticalW2(const int k_h, const int k_v) {
    const int w2h = 2 * (k_h + 1) * (k_h + 2) * (k_v + 1);
    h_vol = 2 * k_h * (k_h + 1) * (k_v + 1);
    const int v_vol = (k_h + 1) * (k_h + 1) * k_v;
    vol = h_vol + v_vol;
    w2h_plus_v_vol = w2h + v_vol;
  }
  // df is zero-based.
  LFRIC_KERNEL bool operator()(const int df) const {
    return df >= h_vol && (df < vol || df >= w2h_plus_v_vol);
  }
};

// weighted_proj_2thetav_kernel (the vertical-only form, any order): the
// pressure gradient's dependence on theta, p2theta: Wtheta -> W2.
template <class Real>
struct weighted_proj_2thetav_kernel {
  static constexpr const char* name = "weighted_proj_2thetav";
  static constexpr auto meta_args = psy::args(psy::operator_(GH_REAL, GH_WRITE, W2, ANY_SPACE(9)),  // projection
                                              field(GH_REAL, GH_READ, W3),                         // exner
                                              field(GH_REAL, GH_READ, ANY_SPACE(9)),               // moist_dyn_factor
                                              scalar(GH_INTEGER, GH_READ),                         // element_order_h
                                              scalar(GH_INTEGER, GH_READ));                        // element_order_v
  static constexpr auto meta_funcs = psy::funcs(psy::func(W2, GH_BASIS, GH_DIFF_BASIS),
                                                psy::func(ANY_SPACE(9), GH_BASIS, GH_DIFF_BASIS),
                                                psy::func(W3, GH_BASIS));
  static constexpr auto gh_shape = GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<Real>& projection,
                               const psy::in<Real>& exner, const psy::in<Real>& moist_dyn_factor,
                               const int& element_order_h, const int& element_order_v, const psy::Basis& w2_b,
                               const psy::Basis& w2_db, const psy::Basis& wt_b, const psy::Basis& wt_db,
                               const psy::Basis& w3_b, const psy::Quadrature& qr) const {
    const int ndf_w2 = projection.ndf_to(), ndf_wt = moist_dyn_factor.ndf(), ndf_w3 = exner.ndf();
    const BasisAs<Real> basis_w2{w2_b}, diff_basis_w2{w2_db}, basis_wt{wt_b}, diff_basis_wt{wt_db}, basis_w3{w3_b};
    const VerticalW2 vert(element_order_h, element_order_v);
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df2 = 0; df2 < ndf_w2; ++df2)
        for (int df0 = 0; df0 < ndf_wt; ++df0) projection(k, df2, df0) = 0;
      for (int qp2 = 0; qp2 < qr.nqp_v; ++qp2)
        for (int qp1 = 0; qp1 < qr.nqp_h; ++qp1) {
          const int p = qp1 + qp2 * qr.nqp_h;
          Real exner_quad = 0;
          for (int df = 0; df < ndf_w3; ++df) exner_quad = exner_quad + exner(df, k) * basis_w3(0, df, p);
          const Real integrand = exner_quad * static_cast<Real>(qr.wqp_h(qp1) * qr.wqp_v(qp2));
          for (int df0 = 0; df0 < ndf_wt; ++df0)
            for (int df2 = vert.h_vol; df2 < ndf_w2; ++df2)
              if (vert(df2)) {
                Real dot = 0;
                for (int d = 0; d < 3; ++d) dot = dot + basis_w2(d, df2, p) * diff_basis_wt(d, df0, p);
                const Real div_gamma_v = diff_basis_w2(0, df2, p) * basis_wt(0, df0, p) + dot;
                projection(k, df2, df0) = projection(k, df2, df0) + integrand * div_gamma_v * moist_dyn_factor(df0, k);
              }
        }
    }
  }
};

// weighted_proj_theta2v_kernel (the vertical-only form, any order): the
// advection of the reference theta by the wind, ptheta2: W2 -> Wtheta.
template <class Real>
struct weighted_proj_theta2v_kernel {
  static constexpr const char* name = "weighted_proj_theta2v";
  static constexpr auto meta_args = psy::args(psy::operator_(GH_REAL, GH_WRITE, Wtheta, W2),  // projection
                                              field(GH_REAL, GH_READ, Wtheta),               // theta
                                              scalar(GH_INTEGER, GH_READ),                   // element_order_h
                                              scalar(GH_INTEGER, GH_READ));                  // element_order_v
  static constexpr auto meta_funcs =
      psy::funcs(psy::func(Wtheta, GH_BASIS, GH_DIFF_BASIS), psy::func(W2, GH_BASIS, GH_DIFF_BASIS));
  static constexpr auto gh_shape = GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<Real>& projection,
                               const psy::in<Real>& theta, const int& element_order_h, const int& element_order_v,
                               const psy::Basis& wt_b, const psy::Basis& wt_db, const psy::Basis& w2_b,
                               const psy::Basis& w2_db, const psy::Quadrature& qr) const {
    const int ndf_wt = theta.ndf(), ndf_w2 = projection.ndf_from();
    const BasisAs<Real> basis_wt{wt_b}, diff_basis_wt{wt_db}, basis_w2{w2_b}, diff_basis_w2{w2_db};
    const VerticalW2 vert(element_order_h, element_order_v);
    for (int k = 0; k < col.nlayers; ++k) {
      for (int dft = 0; dft < ndf_wt; ++dft)
        for (int df2 = 0; df2 < ndf_w2; ++df2) projection(k, dft, df2) = 0;
      for (int qp2 = 0; qp2 < qr.nqp_v; ++qp2)
        for (int qp1 = 0; qp1 < qr.nqp_h; ++qp1) {
          const int p = qp1 + qp2 * qr.nqp_h;
          Real theta_at_quad = 0;
          for (int df = 0; df < ndf_wt; ++df) theta_at_quad = theta_at_quad + theta(df, k) * basis_wt(0, df, p);
          const Real i1 = theta_at_quad * static_cast<Real>(qr.wqp_h(qp1) * qr.wqp_v(qp2));
          for (int df2 = vert.h_vol; df2 < ndf_w2; ++df2)
            if (vert(df2))
              for (int dft = 0; dft < ndf_wt; ++dft) {
                Real dot = 0;
                for (int d = 0; d < 3; ++d) dot = dot + diff_basis_wt(d, dft, p) * basis_w2(d, df2, p);
                const Real div_gamma_v = basis_wt(0, dft, p) * diff_basis_w2(0, df2, p) + dot;
                projection(k, dft, df2) = projection(k, dft, df2) - div_gamma_v * i1;
              }
        }
    }
  }
};

// weighted_proj_2theta_kernel: p2theta with every W2 dof (the horizontal part
// as well).
template <class Real>
struct weighted_proj_2theta_kernel {
  static constexpr const char* name = "weighted_proj_2theta";
  static constexpr auto meta_args = psy::args(psy::operator_(GH_REAL, GH_WRITE, W2, ANY_SPACE(9)),  // projection
                                              field(GH_REAL, GH_READ, W3),                         // exner
                                              field(GH_REAL, GH_READ, ANY_SPACE(9)));              // moist_dyn_factor
  static constexpr auto meta_funcs = psy::funcs(psy::func(W2, GH_BASIS, GH_DIFF_BASIS),
                                                psy::func(ANY_SPACE(9), GH_BASIS, GH_DIFF_BASIS),
                                                psy::func(W3, GH_BASIS));
  static constexpr auto gh_shape = GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<Real>& projection,
                               const psy::in<Real>& exner, const psy::in<Real>& moist_dyn_factor,
                               const psy::Basis& w2_b, const psy::Basis& w2_db, const psy::Basis& wt_b,
                               const psy::Basis& wt_db, const psy::Basis& w3_b, const psy::Quadrature& qr) const {
    const int ndf_w2 = projection.ndf_to(), ndf_wt = moist_dyn_factor.ndf(), ndf_w3 = exner.ndf();
    const BasisAs<Real> basis_w2{w2_b}, diff_basis_w2{w2_db}, basis_wt{wt_b}, diff_basis_wt{wt_db}, basis_w3{w3_b};
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df2 = 0; df2 < ndf_w2; ++df2)
        for (int df0 = 0; df0 < ndf_wt; ++df0) projection(k, df2, df0) = 0;
      for (int qp2 = 0; qp2 < qr.nqp_v; ++qp2)
        for (int qp1 = 0; qp1 < qr.nqp_h; ++qp1) {
          const int p = qp1 + qp2 * qr.nqp_h;
          Real exner_quad = 0;
          for (int df = 0; df < ndf_w3; ++df) exner_quad = exner_quad + exner(df, k) * basis_w3(0, df, p);
          const Real integrand = exner_quad * static_cast<Real>(qr.wqp_h(qp1) * qr.wqp_v(qp2));
          for (int df0 = 0; df0 < ndf_wt; ++df0)
            for (int df2 = 0; df2 < ndf_w2; ++df2) {
              Real dot = 0;
              for (int d = 0; d < 3; ++d) dot = dot + basis_w2(d, df2, p) * diff_basis_wt(d, df0, p);
              const Real div_gamma_v = diff_basis_w2(0, df2, p) * basis_wt(0, df0, p) + dot;
              projection(k, df2, df0) = projection(k, df2, df0) + integrand * div_gamma_v * moist_dyn_factor(df0, k);
            }
        }
    }
  }
};

// weighted_proj_theta2_kernel: ptheta2 with every W2 dof.
template <class Real>
struct weighted_proj_theta2_kernel {
  static constexpr const char* name = "weighted_proj_theta2";
  static constexpr auto meta_args = psy::args(psy::operator_(GH_REAL, GH_WRITE, Wtheta, W2),  // projection
                                              field(GH_REAL, GH_READ, Wtheta));              // theta
  static constexpr auto meta_funcs =
      psy::funcs(psy::func(Wtheta, GH_BASIS, GH_DIFF_BASIS), psy::func(W2, GH_BASIS, GH_DIFF_BASIS));
  static constexpr auto gh_shape = GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<Real>& projection,
                               const psy::in<Real>& theta, const psy::Basis& wt_b, const psy::Basis& wt_db,
                               const psy::Basis& w2_b, const psy::Basis& w2_db, const psy::Quadrature& qr) const {
    const int ndf_wt = theta.ndf(), ndf_w2 = projection.ndf_from();
    const BasisAs<Real> basis_wt{wt_b}, diff_basis_wt{wt_db}, basis_w2{w2_b}, diff_basis_w2{w2_db};
    for (int k = 0; k < col.nlayers; ++k) {
      for (int dft = 0; dft < ndf_wt; ++dft)
        for (int df2 = 0; df2 < ndf_w2; ++df2) projection(k, dft, df2) = 0;
      for (int qp2 = 0; qp2 < qr.nqp_v; ++qp2)
        for (int qp1 = 0; qp1 < qr.nqp_h; ++qp1) {
          const int p = qp1 + qp2 * qr.nqp_h;
          Real theta_at_quad = 0;
          for (int df = 0; df < ndf_wt; ++df) theta_at_quad = theta_at_quad + theta(df, k) * basis_wt(0, df, p);
          const Real i1 = theta_at_quad * static_cast<Real>(qr.wqp_h(qp1) * qr.wqp_v(qp2));
          for (int df2 = 0; df2 < ndf_w2; ++df2)
            for (int dft = 0; dft < ndf_wt; ++dft) {
              Real dot = 0;
              for (int d = 0; d < 3; ++d) dot = dot + diff_basis_wt(d, dft, p) * basis_w2(d, df2, p);
              const Real div_gamma_v = basis_wt(0, dft, p) * diff_basis_w2(0, df2, p) + dot;
              projection(k, dft, df2) = projection(k, dft, df2) - div_gamma_v * i1;
            }
        }
    }
  }
};

// weighted_proj_theta2_vert_kernel: as ptheta2, in the form the pressure
// (Helmholtz) operator uses: the vertical gradient of the reference theta,
// kept at least one.
template <class Real>
struct weighted_proj_theta2_vert_kernel {
  static constexpr const char* name = "weighted_proj_theta2_vert";
  static constexpr auto meta_args = psy::args(psy::operator_(GH_REAL, GH_WRITE, Wtheta, W2),  // projection
                                              field(GH_REAL, GH_READ, Wtheta),               // theta
                                              scalar(GH_INTEGER, GH_READ),                   // element_order_h
                                              scalar(GH_INTEGER, GH_READ));                  // element_order_v
  static constexpr auto meta_funcs = psy::funcs(psy::func(Wtheta, GH_BASIS, GH_DIFF_BASIS), psy::func(W2, GH_BASIS));
  static constexpr auto gh_shape = GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<Real>& projection,
                               const psy::in<Real>& theta, const int& element_order_h, const int& element_order_v,
                               const psy::Basis& wt_b, const psy::Basis& wt_db, const psy::Basis& w2_b,
                               const psy::Quadrature& qr) const {
    const int ndf_wt = theta.ndf(), ndf_w2 = projection.ndf_from();
    const BasisAs<Real> basis_wt{wt_b}, diff_basis_wt{wt_db}, basis_w2{w2_b};
    const VerticalW2 vert(element_order_h, element_order_v);
    for (int k = 0; k < col.nlayers; ++k) {
      for (int dft = 0; dft < ndf_wt; ++dft)
        for (int df2 = 0; df2 < ndf_w2; ++df2) projection(k, dft, df2) = 0;
      for (int qp2 = 0; qp2 < qr.nqp_v; ++qp2)
        for (int qp1 = 0; qp1 < qr.nqp_h; ++qp1) {
          const int p = qp1 + qp2 * qr.nqp_h;
          const Real wgt = static_cast<Real>(qr.wqp_h(qp1) * qr.wqp_v(qp2));
          Real grad[3] = {0, 0, 0};
          for (int df = 0; df < ndf_wt; ++df)
            for (int d = 0; d < 3; ++d) grad[d] = grad[d] + theta(df, k) * diff_basis_wt(d, df, p);
          grad[2] = grad[2] > Real(1) ? grad[2] : Real(1);
          Real i1[3];
          for (int d = 0; d < 3; ++d) i1[d] = grad[d] * wgt;
          for (int df2 = vert.h_vol; df2 < ndf_w2; ++df2)
            if (vert(df2)) {
              Real i2 = 0;
              for (int d = 0; d < 3; ++d) i2 = i2 + i1[d] * basis_w2(d, df2, p);
              for (int dft = 0; dft < ndf_wt; ++dft) projection(k, dft, df2) = projection(k, dft, df2) + basis_wt(0, dft, p) * i2;
            }
        }
    }
  }
};

// weighted_div_kernel: the divergence of (reference theta times a W2
// function) tested against W3. (Its boundary part, weighted_div_bd, is a
// separate kernel.)
template <class Real>
struct weighted_div_kernel {
  static constexpr const char* name = "weighted_div";
  static constexpr auto meta_args = psy::args(psy::operator_(GH_REAL, GH_WRITE, W2, W3),  // div_star
                                              field(GH_REAL, GH_READ, Wtheta));         // theta_v
  static constexpr auto meta_funcs = psy::funcs(psy::func(W2, GH_BASIS, GH_DIFF_BASIS), psy::func(W3, GH_BASIS),
                                                psy::func(Wtheta, GH_BASIS, GH_DIFF_BASIS));
  static constexpr auto gh_shape = GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<Real>& div, const psy::in<Real>& theta_v,
                               const psy::Basis& w2_b, const psy::Basis& w2_db, const psy::Basis& w3_b,
                               const psy::Basis& wt_b, const psy::Basis& wt_db, const psy::Quadrature& qr) const {
    const int ndf_w2 = div.ndf_to(), ndf_w3 = div.ndf_from(), ndf_wt = theta_v.ndf();
    const BasisAs<Real> basis_w2{w2_b}, diff_basis_w2{w2_db}, basis_w3{w3_b}, basis_wt{wt_b}, diff_basis_wt{wt_db};
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df2 = 0; df2 < ndf_w2; ++df2)
        for (int df3 = 0; df3 < ndf_w3; ++df3) div(k, df2, df3) = 0;
      for (int qp2 = 0; qp2 < qr.nqp_v; ++qp2)
        for (int qp1 = 0; qp1 < qr.nqp_h; ++qp1) {
          const int p = qp1 + qp2 * qr.nqp_h;
          const Real weight = static_cast<Real>(qr.wqp_h(qp1) * qr.wqp_v(qp2));
          Real theta_quad = 0, grad[3] = {0, 0, 0};
          for (int df = 0; df < ndf_wt; ++df) {
            const Real t = theta_v(df, k);
            theta_quad = theta_quad + t * basis_wt(0, df, p);
            for (int d = 0; d < 3; ++d) grad[d] = grad[d] + t * diff_basis_wt(d, df, p);
          }
          for (int df3 = 0; df3 < ndf_w3; ++df3) {
            const Real integrand = weight * basis_w3(0, df3, p);
            for (int df2 = 0; df2 < ndf_w2; ++df2) {
              Real dot = 0;
              for (int d = 0; d < 3; ++d) dot = dot + basis_w2(d, df2, p) * grad[d];
              const Real div_theta_v = diff_basis_w2(0, df2, p) * theta_quad + dot;
              div(k, df2, df3) = div(k, df2, df3) + integrand * div_theta_v;
            }
          }
        }
    }
  }
};

// weighted_proj_theta2_bd_kernel: the side-face part of ptheta2 (theta on a face is the mean of the two cells that
// share it, a depth-1 CROSS stencil). Cells without all four neighbours are skipped (LFRic ticket #2958). The
// Fortran converts its basis functions, weights and normals to r_solver before use; so do the casts here.
template <class Real>
struct weighted_proj_theta2_bd_kernel {
  static constexpr const char* name = "weighted_proj_theta2_bd";
  static constexpr auto meta_args =
      psy::args(psy::operator_(GH_REAL, GH_READWRITE, Wtheta, W2),                         // projection
                field(GH_REAL, GH_READ, Wtheta, psy::STENCIL(psy::CROSS)));                // theta
  static constexpr auto meta_funcs = psy::funcs(psy::func(Wtheta, GH_BASIS), psy::func(W2, GH_BASIS));
  static constexpr auto meta_mesh = psy::mesh_properties(psy::ADJACENT_FACE);
  static constexpr auto meta_reference_element =
      psy::reference_element_properties(psy::OUTWARD_NORMALS_TO_HORIZONTAL_FACES);
  static constexpr auto gh_shape = psy::GH_QUADRATURE_FACE;
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout_operator<Real>& projection,
                               const psy::in_stencil<Real>& theta, const psy::FaceBasis& wt_basis_face,
                               const psy::FaceBasis& w2_basis_face, const int nfaces_re_h,
                               const psy::ReferenceNormals& outward_normals, const psy::AdjacentFaces& adjacent_face,
                               const psy::FaceQuadrature& qr) const {
    if (theta.size() < 5) return;
    const int ndf_wt = theta.ndf(), ndf_w2 = projection.ndf_from();
    for (int k = 0; k < col.nlayers; ++k)
      for (int face = 0; face < nfaces_re_h; ++face) {
        const int face_next = adjacent_face(face);
        for (int qp = 0; qp < qr.nqp_f; ++qp) {
          Real theta_at_fquad = 0, theta_next_at_fquad = 0;
          for (int df = 0; df < ndf_wt; ++df) {
            theta_at_fquad = theta_at_fquad + theta(0, df, k) * static_cast<Real>(wt_basis_face(0, df, qp, face));
            theta_next_at_fquad =
                theta_next_at_fquad + theta(face + 1, df, k) * static_cast<Real>(wt_basis_face(0, df, qp, face_next));
          }
          const Real theta_av = Real(0.5) * (theta_at_fquad + theta_next_at_fquad);
          for (int df2 = 0; df2 < ndf_w2; ++df2) {
            Real v_dot_n = 0;
            for (int d = 0; d < 3; ++d)
              v_dot_n = v_dot_n + static_cast<Real>(w2_basis_face(d, df2, qp, face)) *
                                      static_cast<Real>(outward_normals(d, face));
            const Real flux_term = static_cast<Real>(qr.wqp_f(qp, face)) * theta_av * v_dot_n;
            for (int dft = 0; dft < ndf_wt; ++dft)
              projection(k, dft, df2) =
                  projection(k, dft, df2) + static_cast<Real>(wt_basis_face(0, dft, qp, face)) * flux_term;
          }
        }
      }
  }
};

// weighted_proj_2theta_bd_kernel: the side-face part of p2theta (exner on a face is the mean of the two cells that
// share it).
template <class Real>
struct weighted_proj_2theta_bd_kernel {
  static constexpr const char* name = "weighted_proj_2theta_bd";
  static constexpr auto meta_args =
      psy::args(psy::operator_(GH_REAL, GH_READWRITE, W2, Wtheta),                // projection
                field(GH_REAL, GH_READ, W3, psy::STENCIL(psy::CROSS)),            // exner
                field(GH_REAL, GH_READ, Wtheta));                                 // moist_dyn_factor
  static constexpr auto meta_funcs =
      psy::funcs(psy::func(W2, GH_BASIS), psy::func(Wtheta, GH_BASIS), psy::func(W3, GH_BASIS));
  static constexpr auto meta_mesh = psy::mesh_properties(psy::ADJACENT_FACE);
  static constexpr auto meta_reference_element =
      psy::reference_element_properties(psy::OUTWARD_NORMALS_TO_HORIZONTAL_FACES);
  static constexpr auto gh_shape = psy::GH_QUADRATURE_FACE;
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout_operator<Real>& projection,
                               const psy::in_stencil<Real>& exner, const psy::in<Real>& moist_dyn_factor,
                               const psy::FaceBasis& w2_basis_face, const psy::FaceBasis& wt_basis_face,
                               const psy::FaceBasis& w3_basis_face, const int nfaces_re_h,
                               const psy::ReferenceNormals& outward_normals, const psy::AdjacentFaces& adjacent_face,
                               const psy::FaceQuadrature& qr) const {
    if (exner.size() < 5) return;
    const int ndf_w3 = exner.ndf(), ndf_wt = moist_dyn_factor.ndf(), ndf_w2 = projection.ndf_to();
    for (int k = 0; k < col.nlayers; ++k)
      for (int face = 0; face < nfaces_re_h; ++face) {
        const int face_next = adjacent_face(face);
        for (int qp = 0; qp < qr.nqp_f; ++qp) {
          Real exner_at_fquad = 0, exner_next_at_fquad = 0;
          for (int df = 0; df < ndf_w3; ++df) {
            exner_at_fquad = exner_at_fquad + exner(0, df, k) * static_cast<Real>(w3_basis_face(0, df, qp, face));
            exner_next_at_fquad =
                exner_next_at_fquad + exner(face + 1, df, k) * static_cast<Real>(w3_basis_face(0, df, qp, face_next));
          }
          const Real exner_av = Real(0.5) * (exner_at_fquad + exner_next_at_fquad);
          for (int df0 = 0; df0 < ndf_wt; ++df0) {
            Real normal[3];
            for (int d = 0; d < 3; ++d)
              normal[d] = static_cast<Real>(outward_normals(d, face)) * moist_dyn_factor(df0, k) *
                          static_cast<Real>(wt_basis_face(0, df0, qp, face));
            for (int df2 = 0; df2 < ndf_w2; ++df2) {
              Real dot = 0;
              for (int d = 0; d < 3; ++d) dot = dot + static_cast<Real>(w2_basis_face(d, df2, qp, face)) * normal[d];
              const Real integrand = static_cast<Real>(qr.wqp_f(qp, face)) * exner_av * dot;
              projection(k, df2, df0) = projection(k, df2, df0) - integrand;
            }
          }
        }
      }
  }
};

// weighted_div_bd_kernel: the side-face part of the weighted divergence. v_dot_n is formed in r_def and then
// converted to r_solver, as the Fortran does.
template <class Real>
struct weighted_div_bd_kernel {
  static constexpr const char* name = "weighted_div_bd";
  static constexpr auto meta_args =
      psy::args(psy::operator_(GH_REAL, GH_READWRITE, W2, W3),                       // div
                field(GH_REAL, GH_READ, Wtheta, psy::STENCIL(psy::CROSS)));          // theta
  static constexpr auto meta_funcs =
      psy::funcs(psy::func(W2, GH_BASIS), psy::func(W3, GH_BASIS), psy::func(Wtheta, GH_BASIS));
  static constexpr auto meta_mesh = psy::mesh_properties(psy::ADJACENT_FACE);
  static constexpr auto meta_reference_element =
      psy::reference_element_properties(psy::OUTWARD_NORMALS_TO_HORIZONTAL_FACES);
  static constexpr auto gh_shape = psy::GH_QUADRATURE_FACE;
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout_operator<Real>& div,
                               const psy::in_stencil<Real>& theta, const psy::FaceBasis& w2_basis_face,
                               const psy::FaceBasis& w3_basis_face, const psy::FaceBasis& wt_basis_face,
                               const int nfaces_re_h, const psy::ReferenceNormals& outward_normals,
                               const psy::AdjacentFaces& adjacent_face, const psy::FaceQuadrature& qr) const {
    if (theta.size() < 5) return;
    const int ndf_w2 = div.ndf_to(), ndf_w3 = div.ndf_from(), ndf_wt = theta.ndf();
    for (int k = 0; k < col.nlayers; ++k)
      for (int face = 0; face < nfaces_re_h; ++face) {
        const int face_next = adjacent_face(face);
        for (int qp = 0; qp < qr.nqp_f; ++qp) {
          Real theta_at_fquad = 0, theta_next_at_fquad = 0;
          for (int df = 0; df < ndf_wt; ++df) {
            theta_at_fquad = theta_at_fquad + theta(0, df, k) * static_cast<Real>(wt_basis_face(0, df, qp, face));
            theta_next_at_fquad =
                theta_next_at_fquad + theta(face + 1, df, k) * static_cast<Real>(wt_basis_face(0, df, qp, face_next));
          }
          for (int df3 = 0; df3 < ndf_w3; ++df3)
            for (int df2 = 0; df2 < ndf_w2; ++df2) {
              r_def v_dot_n_rdef = 0.0;
              for (int d = 0; d < 3; ++d)
                v_dot_n_rdef = v_dot_n_rdef + w2_basis_face(d, df2, qp, face) * outward_normals(d, face);
              const Real v_dot_n = static_cast<Real>(v_dot_n_rdef);
              const Real this_bd_term = v_dot_n * theta_at_fquad;
              const Real next_bd_term = -v_dot_n * theta_next_at_fquad;
              const Real integrand = static_cast<Real>(qr.wqp_f(qp, face)) *
                                     static_cast<Real>(w3_basis_face(0, df3, qp, face)) * Real(0.5) *
                                     (this_bd_term + next_bd_term);
              div(k, df2, df3) = div(k, df2, df3) - integrand;
            }
        }
      }
  }
};

// compound_operator_kernel: compound = tau (mass matrix)(differential
// matrix)(field), the field scaling each column of the product.
template <class Real>
struct compound_operator_kernel {
  static constexpr const char* name = "compound_operator";
  static constexpr auto meta_args = psy::args(psy::operator_(GH_REAL, GH_WRITE, ANY_SPACE(1), ANY_SPACE(2)),  // compound
                                              psy::operator_(GH_REAL, GH_READ, ANY_SPACE(1), ANY_SPACE(1)),   // mass_matrix
                                              psy::operator_(GH_REAL, GH_READ, ANY_SPACE(1), ANY_SPACE(2)),   // differential
                                              field(GH_REAL, GH_READ, ANY_SPACE(2)),                          // field
                                              scalar(GH_REAL, GH_READ));                                      // tau
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<Real>& compound,
                               const psy::in_operator<Real>& mass, const psy::in_operator<Real>& diff,
                               const psy::in<Real>& field, const Real& tau) const {
    const int ndf1 = compound.ndf_to(), ndf2 = compound.ndf_from();
    for (int k = 0; k < col.nlayers; ++k)
      for (int df = 0; df < ndf2; ++df)
        for (int i = 0; i < ndf1; ++i) {
          // d = MATMUL(mass(ik,:,:), diff(ik,:,:)): array sections, so the
          // library's column-update loop (terms in order, fused).
          Real d = 0;
          for (int l = 0; l < ndf1; ++l) d = lfric::coords::matmul_step(d, mass(k, i, l), diff(k, l, df));
          compound(k, i, df) = tau * d * field(df, k);
        }
  }
};

// eliminated_theta_q22_kernel: the buoyancy term that eliminating theta
// analytically adds to the wind equation,
// q22(df, df2) = sum norm_u(df) (w_df . e_z) (w_df2 . grad theta) dexner/dz w / det J,
// with dtheta/dz kept at least one. `transform` stands in for the kernel's
// coordinate-system scalars.
template <class Real>
struct eliminated_theta_q22_kernel {
  static constexpr const char* name = "eliminated_theta_q22";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args = psy::args(psy::operator_(GH_REAL, GH_WRITE, W2, W2),                // q22
                                              field(GH_REAL, GH_READ, Wtheta),                         // theta
                                              field(GH_REAL, GH_READ, Wtheta),                         // exner_in_wth
                                              field(GH_REAL, GH_READ, W2),                             // u_normalisation
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),         // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)));    // panel_id
  static constexpr auto meta_funcs = psy::funcs(psy::func(W2, GH_BASIS), psy::func(Wtheta, GH_DIFF_BASIS),
                                                psy::func(ANY_SPACE(9), GH_BASIS, GH_DIFF_BASIS));
  static constexpr auto gh_shape = GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<Real>& m, const psy::in<Real>& theta,
                               const psy::in<Real>& exner_wt, const psy::in<Real>& norm_u,
                               const psy::in_vector<3>& chi, const psy::in<>& panel_id, const psy::Basis& w2_b,
                               const psy::Basis& wt_db, const psy::Basis& chi_basis, const psy::Basis& chi_diff_basis,
                               const psy::Quadrature& qr) const {
    namespace coords = lfric::coords;
    const int ndf_w2 = m.ndf_to(), ndf_wt = theta.ndf(), ndf_chi = chi.ndf();
    const BasisAs<Real> basis_w2{w2_b}, diff_wt{wt_db};
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[lfric::kernels::max_ndf_chi], chi2_e[lfric::kernels::max_ndf_chi], chi3_e[lfric::kernels::max_ndf_chi];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
      }
      for (int i = 0; i < ndf_w2; ++i)
        for (int j = 0; j < ndf_w2; ++j) m(k, i, j) = 0;
      for (int qp2 = 0; qp2 < qr.nqp_v; ++qp2)
        for (int qp1 = 0; qp1 < qr.nqp_h; ++qp1) {
          const int p = qp1 + qp2 * qr.nqp_h;
          r_def jac[3][3], dj;
          coords::quadrature_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, chi_basis,
                                                 chi_diff_basis, p, jac, dj);
          Real grad_theta[3] = {0, 0, 0}, grad_exner[3] = {0, 0, 0};
          for (int df = 0; df < ndf_wt; ++df) {
            grad_theta[2] = grad_theta[2] + theta(df, k) * diff_wt(2, df, p);
            grad_exner[2] = grad_exner[2] + exner_wt(df, k) * diff_wt(2, df, p);
          }
          grad_theta[2] = grad_theta[2] > Real(1) ? grad_theta[2] : Real(1);
          const Real wt_dj = static_cast<Real>(qr.wqp_h(qp1) * qr.wqp_v(qp2) / dj);
          for (int df2 = 0; df2 < ndf_w2; ++df2) {
            Real dot = 0;
            for (int d = 0; d < 3; ++d) dot = dot + grad_theta[d] * basis_w2(d, df2, p);
            Real grad_term[3];
            for (int d = 0; d < 3; ++d) grad_term[d] = wt_dj * dot * grad_exner[d];
            for (int df = 0; df < ndf_w2; ++df) {
              Real dot2 = 0;
              for (int d = 0; d < 3; ++d) dot2 = dot2 + basis_w2(d, df, p) * grad_term[d];
              m(k, df, df2) = m(k, df, df2) + norm_u(df, k) * dot2;
            }
          }
        }
    }
  }
};

// eliminated_theta_q2t_kernel: the dependence of the wind equation on theta
// once theta is eliminated, q2t(df2, dft) = -sum norm_u (w_df2 . e_z)
// dexner/dz gamma_dft w.
template <class Real>
struct eliminated_theta_q2t_kernel {
  static constexpr const char* name = "eliminated_theta_q2t";
  static constexpr auto meta_args = psy::args(psy::operator_(GH_REAL, GH_WRITE, W2, Wtheta),  // q2t
                                              field(GH_REAL, GH_READ, W2),                   // u_normalisation
                                              field(GH_REAL, GH_READ, Wtheta));              // exner_in_wth
  static constexpr auto meta_funcs = psy::funcs(psy::func(W2, GH_BASIS), psy::func(Wtheta, GH_BASIS, GH_DIFF_BASIS));
  static constexpr auto gh_shape = GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<Real>& m, const psy::in<Real>& norm_u,
                               const psy::in<Real>& exner_wt, const psy::Basis& w2_b, const psy::Basis& wt_b,
                               const psy::Basis& wt_db, const psy::Quadrature& qr) const {
    const int ndf_w2 = m.ndf_to(), ndf_wt = m.ndf_from();
    const BasisAs<Real> basis_w2{w2_b}, basis_wt{wt_b}, diff_wt{wt_db};
    for (int k = 0; k < col.nlayers; ++k) {
      for (int i = 0; i < ndf_w2; ++i)
        for (int j = 0; j < ndf_wt; ++j) m(k, i, j) = 0;
      for (int qp2 = 0; qp2 < qr.nqp_v; ++qp2)
        for (int qp1 = 0; qp1 < qr.nqp_h; ++qp1) {
          const int p = qp1 + qp2 * qr.nqp_h;
          Real dexnerdz = 0;
          for (int dft = 0; dft < ndf_wt; ++dft) dexnerdz = dexnerdz + exner_wt(dft, k) * diff_wt(2, dft, p);
          const Real wt_q = static_cast<Real>(qr.wqp_h(qp1) * qr.wqp_v(qp2));
          for (int dft = 0; dft < ndf_wt; ++dft) {
            const Real integrand = wt_q * dexnerdz * basis_wt(0, dft, p);
            for (int df2 = 0; df2 < ndf_w2; ++df2)
              m(k, df2, dft) = m(k, df2, dft) - norm_u(df2, k) * basis_w2(2, df2, p) * integrand;
          }
        }
    }
  }
};

// project_eliminated_theta_q32_kernel: the dependence of the equation of
// state on the wind through theta, M3^-1 (sigma_df, (dtheta/dz / theta) w_df2 . e_z).
template <class Real>
struct project_eliminated_theta_q32_kernel {
  static constexpr const char* name = "project_eliminated_theta_q32";
  static constexpr auto meta_args = psy::args(psy::operator_(GH_REAL, GH_WRITE, W3, W2),  // q32
                                              field(GH_REAL, GH_READ, Wtheta),           // theta
                                              psy::operator_(GH_REAL, GH_READ, W3, W3));  // m3_inv
  static constexpr auto meta_funcs =
      psy::funcs(psy::func(W3, GH_BASIS), psy::func(W2, GH_BASIS), psy::func(Wtheta, GH_BASIS, GH_DIFF_BASIS));
  static constexpr auto gh_shape = GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<Real>& q32, const psy::in<Real>& theta,
                               const psy::in_operator<Real>& m3_inv, const psy::Basis& w3_b, const psy::Basis& w2_b,
                               const psy::Basis& wt_b, const psy::Basis& wt_db, const psy::Quadrature& qr) const {
    constexpr int M = lfric::kernels::max_ndf_local;
    const int ndf_w3 = q32.ndf_to(), ndf_w2 = q32.ndf_from(), ndf_wt = theta.ndf();
    const BasisAs<Real> basis_w3{w3_b}, basis_w2{w2_b}, basis_wt{wt_b}, diff_wt{wt_db};
    for (int k = 0; k < col.nlayers; ++k) {
      Real proj[M][lfric::kernels::max_ndf_vector];
      for (int df = 0; df < ndf_w3; ++df)
        for (int df2 = 0; df2 < ndf_w2; ++df2) proj[df][df2] = 0;
      for (int qp2 = 0; qp2 < qr.nqp_v; ++qp2)
        for (int qp1 = 0; qp1 < qr.nqp_h; ++qp1) {
          const int p = qp1 + qp2 * qr.nqp_h;
          Real theta_q = 0, dthetadz = 0;
          for (int df = 0; df < ndf_wt; ++df) {
            dthetadz = dthetadz + theta(df, k) * diff_wt(2, df, p);
            theta_q = theta_q + theta(df, k) * basis_wt(0, df, p);
          }
          dthetadz = dthetadz > Real(1) ? dthetadz : Real(1);
          const Real wt_q = static_cast<Real>(qr.wqp_h(qp1) * qr.wqp_v(qp2));
          for (int df2 = 0; df2 < ndf_w2; ++df2) {
            const Real integrand = wt_q * dthetadz / theta_q * basis_w2(2, df2, p);
            for (int df = 0; df < ndf_w3; ++df) proj[df][df2] = proj[df][df2] + basis_w3(0, df, p) * integrand;
          }
        }
      // MATMUL(inv_m3(ik,:,:), proj): terms in order, fused.
      for (int df = 0; df < ndf_w3; ++df)
        for (int df2 = 0; df2 < ndf_w2; ++df2) {
          Real sum = 0;
          for (int l = 0; l < ndf_w3; ++l) sum = lfric::coords::matmul_step(sum, m3_inv(k, df, l), proj[l][df2]);
          q32(k, df, df2) = sum;
        }
    }
  }
};

// damping_layer_func (compute_dl_matrix_kernel_mod): the damping-layer profile
// at a height, tapering with latitude.
LFRIC_KERNEL r_def damping_layer_func(const r_def height, const r_def dl_strength, const r_def dl_base_height,
                                                const r_def domain_height, const r_def latitude) {
  const r_def taper_lat = 50.0 * lfric::degrees_to_radians;
  r_def height_star;
  if (psy::abs(latitude) < taper_lat)
    height_star = domain_height + (height - domain_height) * psy::cos(latitude);
  else
    height_star = domain_height + (height - domain_height) * psy::cos(taper_lat);
  if (height_star >= dl_base_height) {
    const r_def sn = psy::sin(0.5 * lfric::PI * (height_star - dl_base_height) / (domain_height - dl_base_height));
    return dl_strength * (sn * sn);
  }
  return 0.0;
}

// compute_dl_matrix_kernel (lowest order): the W2 mass matrix with the rows of
// the vertical wind scaled by (1 + dt mu), mu the damping-layer profile at
// each quadrature point. `transform`, `planar` and `by_latitude` stand in for
// the coordinate-system and damping-layer configuration the Fortran reads from
// modules.
struct compute_dl_matrix_kernel {
  static constexpr const char* name = "compute_dl_matrix";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args = psy::args(psy::operator_(GH_REAL, GH_WRITE, W2, W2),                 // mm
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),           // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),       // panel_id
                                              scalar(GH_REAL, GH_READ),                                  // dl_base
                                              scalar(GH_REAL, GH_READ),                                  // dl_str
                                              scalar(GH_REAL, GH_READ),                                  // domain_height
                                              scalar(GH_REAL, GH_READ),                                  // planet_radius
                                              scalar(GH_INTEGER, GH_READ),                               // element_order_h
                                              scalar(GH_INTEGER, GH_READ),                               // element_order_v
                                              scalar(GH_REAL, GH_READ));                                 // dt
  static constexpr auto meta_funcs =
      psy::funcs(psy::func(ANY_SPACE(9), GH_BASIS, GH_DIFF_BASIS), psy::func(W2, GH_BASIS));
  static constexpr auto gh_shape = GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;
  bool planar, by_latitude;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<>& mm, const psy::in_vector<3>& chi,
                               const psy::in<>& panel_id, const r_def& dl_base, const r_def& dl_str,
                               const r_def& domain_height, const r_def& planet_radius, const int&, const int&,
                               const r_def& dt, const psy::Basis& chi_basis, const psy::Basis& chi_diff_basis,
                               const psy::Basis& basis_w2, const psy::Quadrature& qr) const {
    namespace coords = lfric::coords;
    const int ndf_chi = chi.ndf();
    const int ipanel = static_cast<int>(panel_id(0, 0));
    // factor: dt for the vertical faces (the last 2 dofs at lowest order)
    r_def factor[6];
    for (int df = 0; df < 6; ++df) factor[df] = df >= 4 ? dt : 0.0;
    r_def chi1_e[lfric::kernels::max_ndf_chi], chi2_e[lfric::kernels::max_ndf_chi], chi3_e[lfric::kernels::max_ndf_chi];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
      }
      for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) mm(k, i, j) = 0.0;
      for (int qp2 = 0; qp2 < qr.nqp_v; ++qp2)
        for (int qp1 = 0; qp1 < qr.nqp_h; ++qp1) {
          const int p = qp1 + qp2 * qr.nqp_h;
          r_def jac[3][3], dj;
          coords::quadrature_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, chi_basis,
                                                 chi_diff_basis, p, jac, dj);
          r_def x1 = 0.0, x2 = 0.0, x3 = 0.0;
          for (int dfc = 0; dfc < ndf_chi; ++dfc) {
            x1 = x1 + chi1_e[dfc] * chi_basis(0, dfc, p);
            x2 = x2 + chi2_e[dfc] * chi_basis(0, dfc, p);
            x3 = x3 + chi3_e[dfc] * chi_basis(0, dfc, p);
          }
          r_def mu;
          if (planar) {  // the height is chi_3, with no latitude taper
            mu = damping_layer_func(x3, dl_str, dl_base, domain_height, 0.0);
          } else {
            r_def lon, lat, r;
            lfric::kernels::chi2llr(transform, x1, x2, x3, ipanel, lon, lat, r);
            const r_def z = r - planet_radius;
            mu = damping_layer_func(z, dl_str, dl_base, domain_height, by_latitude ? lat : 0.0);
          }
          const r_def wt = qr.wqp_h(qp1) * qr.wqp_v(qp2) / dj;
          r_def jb[6][3];
          for (int df = 0; df < 6; ++df)
            for (int i = 0; i < 3; ++i) {
              r_def sum = 0.0;
              for (int j = 0; j < 3; ++j) sum = coords::matmul_step(sum, jac[i][j], basis_w2(j, df, p));
              jb[df][i] = sum;
            }
          for (int df2 = 0; df2 < 6; ++df2)
            for (int df = 0; df < 6; ++df) {
              r_def dot = 0.0;
              for (int i = 0; i < 3; ++i) dot = dot + jb[df][i] * jb[df2][i];
              const r_def integrand = wt * dot;
              mm(k, df, df2) = mm(k, df, df2) + (1.0 + factor[df] * mu) * integrand;
            }
        }
    }
  }
};

// lagged_orog_operator_kernel: a copy of the W2 mass matrix without the
// coupling between the horizontal and vertical wind.
struct lagged_orog_operator_kernel {
  static constexpr const char* name = "lagged_orog_operator";
  static constexpr auto meta_args = psy::args(psy::operator_(GH_REAL, GH_WRITE, W2, W2),   // lagged_orog_operator
                                              psy::operator_(GH_REAL, GH_READ, W2, W2));   // mass_matrix1
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<>& lagged,
                               const psy::in_operator<>& mass_matrix1) const {
    for (int k = 0; k < col.nlayers; ++k) {
      for (int i = 0; i < lagged.ndf_to(); ++i)
        for (int j = 0; j < lagged.ndf_from(); ++j) lagged(k, i, j) = 0.0;
      for (int df1 = 0; df1 < 4; ++df1)
        for (int df2 = 0; df2 < 4; ++df2) lagged(k, df1, df2) = mass_matrix1(k, df1, df2);
      for (int df1 = 4; df1 < 6; ++df1)
        for (int df2 = 4; df2 < 6; ++df2) lagged(k, df1, df2) = mass_matrix1(k, df1, df2);
    }
  }
};

// operator_x_plus_ay_kernel: x_plus_ay = x + a y, cell by cell.
struct operator_x_plus_ay_kernel {
  static constexpr const char* name = "operator_x_plus_ay";
  static constexpr auto meta_args = psy::args(psy::operator_(GH_REAL, GH_WRITE, ANY_SPACE(1), ANY_SPACE(2)),  // x_plus_ay
                                              psy::operator_(GH_REAL, GH_READ, ANY_SPACE(1), ANY_SPACE(2)),   // x
                                              scalar(GH_REAL, GH_READ),                                       // a
                                              psy::operator_(GH_REAL, GH_READ, ANY_SPACE(1), ANY_SPACE(2)));  // y
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<>& x_plus_ay,
                               const psy::in_operator<>& x, const r_def& a, const psy::in_operator<>& y) const {
    for (int k = 0; k < col.nlayers; ++k)
      for (int i = 0; i < x.ndf_to(); ++i)
        for (int j = 0; j < x.ndf_from(); ++j) x_plus_ay(k, i, j) = x(k, i, j) + a * y(k, i, j);
  }
};


// The W2 dofs of the lowest-order cube (W, S, E, N, B, T) and the cells of the Helmholtz stencil.
namespace helm {
enum { W2_W = 0, W2_S = 1, W2_E = 2, W2_N = 3, W2_B = 4, W2_T = 5 };
enum { centre = 0, west = 1, south = 2, east = 3, north = 4, down = 5, up = 6, downdown = 7, upup = 8 };
}  // namespace helm

// Port of helmholtz_operator_kernel_mod, through psykal_lite's invoke_helmholtz_operator_kernel_type: the pressure
// equation left when wind, density and potential temperature are eliminated from the linear system, with the wind's
// mass matrix replaced by its lumped diagonal. Nine values per cell: its own, its four neighbours', and two above and
// below. The W2 fields are read at the neighbours through hb_lumped_inv's CROSS2D dofmap (smap_w2), the operators
// at the cells of the LITE_CELL_STENCIL, as the Fortran does. `masked`: the LAM's W2 mask is given; without it the
// mask is one (the Fortran's mask field of ones), and any W2 field may be passed in its place.
template <class Real>
struct helmholtz_operator_kernel {
  static constexpr const char* name = "helmholtz_operator";
  bool masked = false;
  static constexpr auto meta_args = psy::args(field_vector<9>(GH_REAL, GH_WRITE, W3),               // helmholtz
                                              field(GH_REAL, GH_READ, W2, psy::STENCIL(psy::CROSS2D)),  // hb_lumped_inv
                                              field(GH_REAL, GH_READ, W2),                          // u_normalisation
                                              psy::operator_(GH_REAL, GH_READ, W2, W3),              // div_star
                                              field(GH_REAL, GH_READ, Wtheta),                      // mt_lumped_inv
                                              psy::operator_(GH_REAL, GH_READ, Wtheta, W2),          // ptheta2v
                                              psy::operator_(GH_REAL, GH_READ, W3, W2),              // compound_div
                                              psy::operator_(GH_REAL, GH_READ, W3, W3),              // m3_exner_star
                                              psy::operator_(GH_REAL, GH_READ, W3, Wtheta),          // p3theta
                                              field(GH_REAL, GH_READ, W2),                          // w2_mask
                                              scalar(GH_REAL, GH_READ),                             // tau_u_dt_cp
                                              scalar(GH_REAL, GH_READ),                             // tau_t_dt
                                              scalar(GH_REAL, GH_READ));                            // tau_r_dt
  static constexpr auto meta_mesh = psy::mesh_properties(psy::LITE_CELL_STENCIL);
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_vector<9, Real>& helm,
                               const psy::in_stencil2d<Real>& hb, const psy::in<Real>& un,
                               const psy::in_operator<Real>& div_star, const psy::in<Real>& mt_inv,
                               const psy::in_operator<Real>& ptheta2v, const psy::in_operator<Real>& compound_div,
                               const psy::in_operator<Real>& m3_exner_star, const psy::in_operator<Real>& p3theta,
                               const psy::in<Real>& w2_mask, const Real tau_u_dt_cp, const Real tau_t_dt,
                               const Real tau_r_dt, const psy::LiteCellStencil& cell_stencil) const {
    using namespace helm;
    enum { c_ = 0, n_, e_, s_, w_, u_, uu_, d_, dd_ };  // the order of the nine fields
    const int nlayers = col.nlayers;
    const int t_d = 0, t_u = 1;  // Wtheta dofs: bottom and top of the cell
    // The face of each neighbour that the cell's face d1 is (smap_w2(d2, 2, d1) == smap_w2(d1, 1, 1)); missing
    // neighbours get d1.
    int adjacent_face[4];
    for (int d1 = 0; d1 < 4; ++d1) {
      adjacent_face[d1] = -1;
      if (hb.size(d1) > 1)
        for (int d2 = 0; d2 < 4; ++d2)
          if (hb.index(d1, 1, d2) == hb.index(0, 0, d1)) adjacent_face[d1] = d2;
    }
    for (int d1 = 0; d1 < 4; ++d1)
      if (adjacent_face[d1] == -1) adjacent_face[d1] = d1;
    const auto mask = [&](const int i) { return masked ? w2_mask.dof(i) : Real(1); };
    for (int k = 0; k < nlayers; ++k) {
      // a_op(df, e): minus the scaled, lumped-inverse pressure gradient at W2 dof df of stencil entry e.
      Real a_op[6][9];
      for (int df = 0; df < 6; ++df) {
        for (int e = 0; e < 9; ++e) a_op[df][e] = 0;
        {
          const int i = hb.index(0, 0, df) + k;
          a_op[df][centre] = -un.dof(i) * mask(i) * hb.data(i) * div_star(k, df, 0);
        }
        int ec = 0;
        for (int e = 1; e <= 4; ++e)
          if (hb.size(e - 1) > 1) {
            ec = ec + 1;
            const int i = hb.index(e - 1, 1, df) + k;
            a_op[df][e] = -un.dof(i) * mask(i) * hb.data(i) * div_star.at_cell(cell_stencil(ec), k, df, 0);
          }
        const int here = un.index(df) + k;
        if (k > 1) a_op[df][downdown] = -un.dof(here - 2) * mask(here - 2) * hb.data(here - 2) * div_star(k - 2, df, 0);
        if (k > 0) a_op[df][down] = -un.dof(here - 1) * mask(here - 1) * hb.data(here - 1) * div_star(k - 1, df, 0);
        if (k < nlayers - 1) a_op[df][up] = -un.dof(here + 1) * mask(here + 1) * hb.data(here + 1) * div_star(k + 1, df, 0);
        if (k < nlayers - 2) a_op[df][upup] = -un.dof(here + 2) * mask(here + 2) * hb.data(here + 2) * div_star(k + 2, df, 0);
      }
      // No flow through the bottom and top of the domain.
      if (k == 0)
        for (int e = centre; e <= north; ++e) a_op[W2_B][e] = 0;
      if (k == 1) a_op[W2_B][down] = 0;
      if (k == 2) a_op[W2_B][downdown] = 0;
      if (k == nlayers - 3) a_op[W2_T][upup] = 0;
      if (k == nlayers - 2) a_op[W2_T][up] = 0;
      if (k == nlayers - 1)
        for (int e = centre; e <= north; ++e) a_op[W2_T][e] = 0;
      for (int df = 0; df < 6; ++df)
        for (int e = 0; e < 9; ++e) a_op[df][e] = tau_u_dt_cp * a_op[df][e];

      // b_op(dft, vertical W2 dof, layer offset -1..1 stored as 0..2)
      Real b_op[2][2][3];
      for (int df = 0; df < 2; ++df)
        for (int v = 0; v < 2; ++v) {
          b_op[df][v][0] = k > 0 ? mt_inv(df, k - 1) * ptheta2v(k - 1, df, W2_B + v) : Real(0);
          b_op[df][v][1] = mt_inv(df, k) * ptheta2v(k, df, W2_B + v);
          b_op[df][v][2] = k < nlayers - 1 ? mt_inv(df, k + 1) * ptheta2v(k + 1, df, W2_B + v) : Real(0);
          for (int l = 0; l < 3; ++l) b_op[df][v][l] = tau_t_dt * b_op[df][v][l];
        }
      const auto b = [&](const int dft, const int v, const int offset) { return b_op[dft][v][offset + 1]; };

      Real ec_op[6], d_op[2];
      for (int df = 0; df < 6; ++df) ec_op[df] = -tau_r_dt * compound_div(k, 0, df);
      for (int df = 0; df < 2; ++df) d_op[df] = -p3theta(k, 0, df);
      const Real f_op = m3_exner_star(k, 0, 0);

      helm(e_, 0, k) = ec_op[W2_E] * a_op[adjacent_face[W2_E]][east];
      helm(w_, 0, k) = ec_op[W2_W] * a_op[adjacent_face[W2_W]][west];
      helm(n_, 0, k) = ec_op[W2_N] * a_op[adjacent_face[W2_N]][north];
      helm(s_, 0, k) = ec_op[W2_S] * a_op[adjacent_face[W2_S]][south];
      helm(u_, 0, k) = ec_op[W2_T] * a_op[W2_B][up];
      helm(d_, 0, k) = ec_op[W2_B] * a_op[W2_T][down];
      helm(uu_, 0, k) = 0;
      helm(dd_, 0, k) = 0;
      helm(c_, 0, k) = ec_op[W2_E] * a_op[W2_E][centre] + ec_op[W2_W] * a_op[W2_W][centre] +
                       ec_op[W2_N] * a_op[W2_N][centre] + ec_op[W2_S] * a_op[W2_S][centre] +
                       ec_op[W2_T] * a_op[W2_T][centre] + ec_op[W2_B] * a_op[W2_B][centre];

      helm(u_, 0, k) = helm(u_, 0, k) +
                       d_op[t_u] * (b(t_d, t_u, 1) * a_op[W2_T][up] + b(t_d, t_d, 1) * a_op[W2_B][up] +
                                    b(t_u, t_u, 0) * a_op[W2_B][up]) +
                       d_op[t_d] * b(t_d, t_u, 0) * a_op[W2_B][up];
      helm(d_, 0, k) = helm(d_, 0, k) +
                       d_op[t_d] * (b(t_u, t_d, -1) * a_op[W2_B][down] + b(t_u, t_u, -1) * a_op[W2_T][down] +
                                    b(t_d, t_d, 0) * a_op[W2_T][down]) +
                       d_op[t_u] * b(t_u, t_d, 0) * a_op[W2_T][down];
      helm(uu_, 0, k) = helm(uu_, 0, k) + d_op[t_u] * b(t_d, t_u, 1) * a_op[W2_B][upup];
      helm(dd_, 0, k) = helm(dd_, 0, k) + d_op[t_d] * b(t_u, t_d, -1) * a_op[W2_T][downdown];
      helm(c_, 0, k) = helm(c_, 0, k) +
                       d_op[t_u] * (b(t_d, t_d, 1) * a_op[W2_T][centre] + b(t_u, t_u, 0) * a_op[W2_T][centre] +
                                    b(t_u, t_d, 0) * a_op[W2_B][centre]) +
                       d_op[t_d] * (b(t_u, t_u, -1) * a_op[W2_B][centre] + b(t_d, t_u, 0) * a_op[W2_T][centre] +
                                    b(t_d, t_d, 0) * a_op[W2_B][centre]);
      helm(c_, 0, k) = helm(c_, 0, k) + f_op;
    }
  }
};

// Port of elim_helmholtz_operator_kernel_mod, through psykal_lite's invoke_elim_helmholtz_operator_kernel_type: the
// pressure operator when theta has been eliminated analytically. As helmholtz_operator, without the separate theta
// terms: they are in q32_theta and q22. The stencil is hb_lumped_inv's CROSS dofmap (smap_w2(df, e)) and the
// LITE_CELL_STENCIL, entry by entry. The W2 mask is one: the port has no LAM with this kernel, and takes no mask.
template <class Real>
struct elim_helmholtz_operator_kernel {
  static constexpr const char* name = "elim_helmholtz_operator";
  static constexpr auto meta_args = psy::args(field_vector<9>(GH_REAL, GH_WRITE, W3),               // helmholtz
                                              field(GH_REAL, GH_READ, W2, psy::STENCIL(psy::CROSS)),  // hb_lumped_inv
                                              field(GH_REAL, GH_READ, W2),                          // u_normalisation
                                              psy::operator_(GH_REAL, GH_READ, W2, W3),              // div_star
                                              psy::operator_(GH_REAL, GH_READ, W3, W3),              // m3_exner_star
                                              psy::operator_(GH_REAL, GH_READ, W3, W2),              // q32_rho
                                              psy::operator_(GH_REAL, GH_READ, W3, W2),              // q32_theta
                                              scalar(GH_REAL, GH_READ),                             // tau_u_dt_cp
                                              scalar(GH_REAL, GH_READ),                             // tau_r_dt
                                              scalar(GH_REAL, GH_READ));                            // tau_t_dt
  static constexpr auto meta_mesh = psy::mesh_properties(psy::LITE_CELL_STENCIL);
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_vector<9, Real>& helm,
                               const psy::in_stencil<Real>& hb, const psy::in<Real>& un,
                               const psy::in_operator<Real>& div_star, const psy::in_operator<Real>& m3_exner_star,
                               const psy::in_operator<Real>& q32_rho, const psy::in_operator<Real>& q32_theta,
                               const Real tau_u_dt_cp, const Real tau_r_dt, const Real tau_t_dt,
                               const psy::LiteCellStencil& cell_stencil) const {
    using namespace helm;
    enum { c_ = 0, n_, e_, s_, w_, u_, uu_, d_, dd_ };
    const int nlayers = col.nlayers;
    // smap_w2(d2, 1 + d1) == smap_w2(d1, 1); a face with no match keeps d1.
    int adjacent_face[4];
    for (int d1 = 0; d1 < 4; ++d1) {
      adjacent_face[d1] = d1;
      for (int d2 = 0; d2 < 4; ++d2)
        if (hb.index(1 + d1, d2) == hb.index(0, d1)) adjacent_face[d1] = d2;
    }
    for (int k = 0; k < nlayers; ++k) {
      Real a_op[6][7];
      for (int df = 0; df < 6; ++df) {
        for (int e = 0; e < 7; ++e) a_op[df][e] = 0;
        for (int e = 0; e < cell_stencil.size(); ++e) {
          const int c = cell_stencil(e);
          if (c < 0) continue;  // the Fortran reads cell 0's column, out of the array
          const int i = hb.index(e, df) + k;
          a_op[df][e] = -un.dof(i) * Real(1) * hb.data(i) * div_star.at_cell(c, k, df, 0) * tau_u_dt_cp;
        }
        const int here = un.index(df) + k;
        if (k > 0) a_op[df][down] = -un.dof(here - 1) * Real(1) * hb.data(here - 1) * div_star(k - 1, df, 0) * tau_u_dt_cp;
        if (k < nlayers - 1) a_op[df][up] = -un.dof(here + 1) * Real(1) * hb.data(here + 1) * div_star(k + 1, df, 0) * tau_u_dt_cp;
      }
      if (k == 0)
        for (int e = centre; e <= north; ++e) a_op[W2_B][e] = 0;
      if (k == 1) a_op[W2_B][down] = 0;
      if (k == nlayers - 2) a_op[W2_T][up] = 0;
      if (k == nlayers - 1)
        for (int e = centre; e <= north; ++e) a_op[W2_T][e] = 0;
      Real b_op[6];
      for (int df = 0; df < 6; ++df) b_op[df] = tau_r_dt * q32_rho(k, 0, df) + tau_t_dt * q32_theta(k, 0, df);
      const Real c_op = m3_exner_star(k, 0, 0);
      helm(e_, 0, k) = -b_op[W2_E] * a_op[adjacent_face[W2_E]][east];
      helm(w_, 0, k) = -b_op[W2_W] * a_op[adjacent_face[W2_W]][west];
      helm(n_, 0, k) = -b_op[W2_N] * a_op[adjacent_face[W2_N]][north];
      helm(s_, 0, k) = -b_op[W2_S] * a_op[adjacent_face[W2_S]][south];
      helm(u_, 0, k) = -b_op[W2_T] * a_op[W2_B][up];
      helm(d_, 0, k) = -b_op[W2_B] * a_op[W2_T][down];
      helm(uu_, 0, k) = 0;
      helm(dd_, 0, k) = 0;
      helm(c_, 0, k) = -b_op[W2_E] * a_op[W2_E][centre] - b_op[W2_W] * a_op[W2_W][centre] -
                       b_op[W2_N] * a_op[W2_N][centre] - b_op[W2_S] * a_op[W2_S][centre] -
                       b_op[W2_T] * a_op[W2_T][centre] - b_op[W2_B] * a_op[W2_B][centre];
      helm(c_, 0, k) = helm(c_, 0, k) + c_op;
    }
  }
};

}  // namespace gungho_model::siop
