// Kernels of the semi-implicit time step that work on fields alone (see
// semi_implicit.cpp): each a functor carrying the Fortran kernel's metadata,
// with an operator() for one column, run by psy::invoke.
#pragma once

#include <Kokkos_Core.hpp>

#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"
#include "components/science/coordinates.hpp"
#include "components/science/kernels.hpp"

namespace gungho_model::sik {

using lfric::r_def;
namespace psy = lfric::psy;
using psy::CELL_COLUMN;
using psy::CROSS2D;
using psy::GH_BASIS;
using psy::GH_DIFF_BASIS;
using psy::GH_EVALUATOR;
using psy::GH_QUADRATURE_XYoZ;
using psy::ANY_DISCONTINUOUS_SPACE;
using psy::GH_INC;
using psy::GH_READWRITE;
using psy::GH_INTEGER;
using psy::GH_LOGICAL;
using psy::GH_READ;
using psy::GH_REAL;
using psy::GH_WRITE;
using psy::STENCIL;
using psy::ANY_SPACE;
using psy::W2;
using psy::W2H;
using psy::W2V;
using psy::W3;
using psy::Wtheta;
using psy::field;
using psy::field_vector;
using psy::scalar;

inline constexpr int max_layers = lfric::max_column_layers;  // the longest column tri_solve_kernel can solve

// tri_solve_kernel: the tridiagonal solver (Thomas algorithm) of the
// pressure preconditioner, column by column.
template <class Real>
struct tri_solve_kernel {
  static constexpr const char* name = "tri_solve";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),                // y
                                              field(GH_REAL, GH_READ, W3),                 // x
                                              field_vector<3>(GH_REAL, GH_READ, W3));      // tri_0, tri_plus, tri_minus
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr std::size_t column_scratch_bytes(const int levels) {
    return 2 * lfric::column_array_bytes<Real>(levels);
  }
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<Real>& y, const psy::in<Real>& x,
                               const psy::in_vector<3, Real>& tri) const {
    const int nlayers = col.nlayers;
    LFRIC_COLUMN_SCRATCH(col);
    LFRIC_COLUMN_ARRAY(Real, x_new, column_levels);
    LFRIC_COLUMN_ARRAY(Real, tri_plus_new, column_levels);
    Real denom = Real(1) / tri(0, 0, 0);
    tri_plus_new[0] = tri(1, 0, 0) * denom;
    x_new[0] = x(0, 0) * denom;
    for (int k = 1; k <= nlayers - 1; ++k) {
      denom = Real(1) / (tri(0, 0, k) - tri(2, 0, k) * tri_plus_new[k - 1]);
      tri_plus_new[k] = tri(1, 0, k) * denom;
      x_new[k] = (x(0, k) - tri(2, 0, k) * x_new[k - 1]) * denom;
    }
    y(0, nlayers - 1) = x_new[nlayers - 1];
    for (int k = nlayers - 2; k >= 0; --k) y(0, k) = x_new[k] - tri_plus_new[k] * y(0, k + 1);
  }
};

// apply_helmholtz_operator_kernel: y = H x for the lowest-order pressure
// (Helmholtz) operator, whose coefficients are the nine fields C, N, E, S, W
// (the horizontal five-point stencil), U, UU (the next two levels up) and D,
// DD (the next two down).
template <class Real>
struct apply_helmholtz_operator_kernel {
  static constexpr const char* name = "apply_helmholtz_operator";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),                          // y
                                              field(GH_REAL, GH_READ, W3, STENCIL(CROSS2D)),         // x
                                              field_vector<9>(GH_REAL, GH_READ, W3),                 // Helm_C ... Helm_DD
                                              scalar(GH_LOGICAL, GH_READ));                          // limited_area
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<Real>& y, const psy::in_stencil2d<Real>& x,
                               const psy::in_vector<9, Real>& helm, const bool& limited_area) const {
    enum { C, N, E, S, W, U, UU, D, DD };
    const int nlayers = col.nlayers;
    if (limited_area) {
      // Branches W, S, E, N; in each, the cell itself (coefficient 0) then its neighbours.
      Real coeff[2][4];
      for (int branch = 0; branch < 4; ++branch) coeff[0][branch] = 0;
      for (int k = 0; k < nlayers; ++k) {
        coeff[1][0] = helm(W, 0, k);
        coeff[1][1] = helm(S, 0, k);
        coeff[1][2] = helm(E, 0, k);
        coeff[1][3] = helm(N, 0, k);
        y(0, k) = helm(C, 0, k) * x(0, 0, 0, k);
        for (int branch = 0; branch < 4; ++branch)
          for (int cell = 0; cell < x.size(branch); ++cell)
            y(0, k) = y(0, k) + coeff[cell][branch] * x(branch, cell, 0, k);
      }
    } else {
      for (int k = 0; k < nlayers; ++k)
        y(0, k) = helm(C, 0, k) * x(0, 0, 0, k) + helm(W, 0, k) * x(0, 1, 0, k) + helm(S, 0, k) * x(1, 1, 0, k) +
                  helm(E, 0, k) * x(2, 1, 0, k) + helm(N, 0, k) * x(3, 1, 0, k);
    }
    for (int k = 0; k <= nlayers - 3; ++k)
      y(0, k) = y(0, k) + helm(U, 0, k) * x(0, 0, 0, k + 1) + helm(UU, 0, k) * x(0, 0, 0, k + 2);
    int k = nlayers - 2;
    y(0, k) = y(0, k) + helm(U, 0, k) * x(0, 0, 0, k + 1);
    k = 1;
    y(0, k) = y(0, k) + helm(D, 0, k) * x(0, 0, 0, k - 1);
    for (k = 2; k <= nlayers - 1; ++k)
      y(0, k) = y(0, k) + helm(D, 0, k) * x(0, 0, 0, k - 1) + helm(DD, 0, k) * x(0, 0, 0, k - 2);
  }
};

// pressure_gradient_p0_kernel: the pressure gradient and geopotential terms
// of the momentum equation for lowest-order elements; theta on a side face is
// the mean of the two cells there.
struct pressure_gradient_p0_kernel {
  static constexpr const char* name = "pressure_gradient_p0";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, W2),                         // rhs
                                              field(GH_REAL, GH_READ, W3),                        // exner
                                              field(GH_REAL, GH_READ, W3),                        // geopotential
                                              field(GH_REAL, GH_READ, Wtheta, STENCIL(CROSS2D)),  // theta_v
                                              scalar(GH_REAL, GH_READ));                          // cp
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& rhs, const psy::in<>& exner,
                               const psy::in<>& geopotential, const psy::in_stencil2d<>& theta_v,
                               const r_def& cp) const {
    const r_def div_v[6] = {-1.0, 1.0, 1.0, -1.0, -1.0, 1.0};
    // Horizontal gradients: none where there is no neighbouring cell.
    for (int df = 0; df < 4; ++df) {
      if (theta_v.size(df) > 1) {
        for (int k = 0; k < col.nlayers; ++k) {
          const r_def theta_v_here = 0.5 * (theta_v(df, 0, 0, k) + theta_v(df, 0, 1, k));
          const r_def theta_v_next = 0.5 * (theta_v(df, 1, 0, k) + theta_v(df, 1, 1, k));
          const r_def theta_av = 0.5 * (theta_v_here + theta_v_next);
          rhs(df, k) = rhs(df, k) + cp * theta_av * exner(0, k) * div_v[df] + geopotential(0, k) * div_v[df];
        }
      }
    }
    // Vertical gradients
    for (int df = 0; df < 2; ++df) {
      const int dfv = df + 4;
      for (int k = 0; k < col.nlayers; ++k)
        rhs(dfv, k) = rhs(dfv, k) + cp * theta_v(0, 0, df, k) * exner(0, k) * div_v[dfv] +
                      geopotential(0, k) * div_v[dfv];
    }
  }
};

// scaled_matrix_vector_kernel: lhs += scalar M x y z, a column at a time (the
// factors y and z live on lhs's space). Part of the grad(p) term of the
// pressure operator.
template <class Real>
struct scaled_matrix_vector_kernel {
  static constexpr const char* name = "scaled_matrix_vector";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, W2),                   // lhs
                                              field(GH_REAL, GH_READ, W3),                  // x
                                              psy::operator_(GH_REAL, GH_READ, W2, W3),     // matrix
                                              field(GH_REAL, GH_READ, W2),                  // y
                                              field(GH_REAL, GH_READ, W2),                  // z
                                              scalar(GH_REAL, GH_READ));                    // scalar
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<Real>& lhs, const psy::in<Real>& x,
                               const psy::in_operator<Real>& matrix, const psy::in<Real>& y, const psy::in<Real>& z,
                               const Real& scalar) const {
    for (int df = 0; df < lhs.ndf(); ++df)
      for (int df2 = 0; df2 < x.ndf(); ++df2)
        for (int k = 0; k < col.nlayers; ++k)
          lhs(df, k) = lhs(df, k) + scalar * matrix(k, df, df2) * x(df2, k) * y(df, k) * z(df, k);
  }
};

// apply_variable_hx_kernel: the pressure equation's rows for a wind x and
// pressure p,
// lhs = M3 p + const_div div x + const_theta P3t (Mt^-1 Pt2 x),
// with the theta increment Pt2 x summed over the column first. Each MATMUL
// with a vector is a sequence of fused multiply-adds.
template <class Real>
struct apply_variable_hx_kernel {
  static constexpr const char* name = "apply_variable_hx";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),                 // lhs
                                              field(GH_REAL, GH_READ, W2),                  // x
                                              field(GH_REAL, GH_READ, Wtheta),              // mt_inv
                                              field(GH_REAL, GH_READ, W3),                  // pressure
                                              psy::operator_(GH_REAL, GH_READ, W3, W2),     // div
                                              psy::operator_(GH_REAL, GH_READ, W3, Wtheta), // p3t
                                              psy::operator_(GH_REAL, GH_READ, Wtheta, W2), // pt2
                                              psy::operator_(GH_REAL, GH_READ, W3, W3),     // m3
                                              scalar(GH_REAL, GH_READ),                     // const_div
                                              scalar(GH_REAL, GH_READ));                    // const_theta
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr int max_ndf = 12;
  static constexpr std::size_t column_scratch_bytes(const int levels) {
    return lfric::column_array_bytes<Real>(2 * levels * max_ndf);
  }
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<Real>& lhs, const psy::in<Real>& x,
                               const psy::in<Real>& mt_inv, const psy::in<Real>& pressure,
                               const psy::in_operator<Real>& div, const psy::in_operator<Real>& p3t,
                               const psy::in_operator<Real>& pt2, const psy::in_operator<Real>& m3,
                               const Real& const_div, const Real& const_theta) const {
    namespace coords = lfric::coords;
    const int nlayers = col.nlayers;
    const int ndf_w3 = lhs.ndf(), ndf_w2 = x.ndf(), ndf_wt = mt_inv.ndf();
    // t is indexed from the column's smallest Wtheta dof.
    int is = mt_inv.index(0);
    for (int df = 1; df < ndf_wt; ++df) is = mt_inv.index(df) < is ? mt_inv.index(df) : is;
    int ie = mt_inv.index(0);
    for (int df = 1; df < ndf_wt; ++df) ie = mt_inv.index(df) > ie ? mt_inv.index(df) : ie;
    ie = ie + nlayers - 1;
    LFRIC_COLUMN_SCRATCH(col);
    LFRIC_COLUMN_ARRAY(Real, t, 2 * column_levels * max_ndf);
    for (int i = 0; i <= ie - is; ++i) t[i] = 0;
    for (int k = 0; k < nlayers; ++k)
      for (int df = 0; df < ndf_wt; ++df) {
        Real te = 0;
        for (int j = 0; j < ndf_w2; ++j) te = coords::matmul_step(te, pt2(k, df, j), x(j, k));
        t[mt_inv.index(df) + k - is] = t[mt_inv.index(df) + k - is] + te;
      }
    for (int k = 0; k < nlayers; ++k) {
      Real t_e[max_ndf];
      for (int df = 0; df < ndf_wt; ++df) t_e[df] = t[mt_inv.index(df) + k - is] * mt_inv(df, k);
      for (int df = 0; df < ndf_w3; ++df) {
        Real a = 0, b = 0, c = 0;
        for (int j = 0; j < ndf_w3; ++j) a = coords::matmul_step(a, m3(k, df, j), pressure(j, k));
        for (int j = 0; j < ndf_w2; ++j) b = coords::matmul_step(b, div(k, df, j), x(j, k));
        for (int j = 0; j < ndf_wt; ++j) c = coords::matmul_step(c, p3t(k, df, j), t_e[j]);
        lhs(df, k) = a + const_div * b + const_theta * c;
      }
    }
  }
};

// apply_mixed_wp_operator_kernel: the vertical wind and pressure rows of the
// mixed operator, a column at a time. The theta increment the wind implies
// (Mtheta^-1 Ptheta2 (uv, w)) is formed at each level of the column first.
// apply_mixed_u_operator_kernel: the horizontal wind row of the mixed operator, into a field in which every cell
// has its own four face values (so that nothing need be exchanged first):
// lhs_uv = norm_u * (Mu^{c,d} (uv, w) - const_u * grad * exner).
// The metadata names W2broken; mixed_operator_alg gives it the W2Hbroken field (w2_parts).
template <class Real>
struct apply_mixed_u_operator_kernel {
  static constexpr const char* name = "apply_mixed_u_operator";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, psy::W2broken),   // lhs_uv
                                              field(GH_REAL, GH_READ, W2H),                  // uv'
                                              field(GH_REAL, GH_READ, W2V),                  // w'
                                              field(GH_REAL, GH_READ, W3),                   // exner'
                                              psy::operator_(GH_REAL, GH_READ, W2, W2),      // Mu^{c,d}
                                              psy::operator_(GH_REAL, GH_READ, W2, W3),      // grad
                                              field(GH_REAL, GH_READ, W2),                   // norm_u
                                              scalar(GH_REAL, GH_READ));                     // const_u
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr bool w2_parts = true;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<Real>& lhs_uv, const psy::in<Real>& wind_uv,
                               const psy::in<Real>& wind_w, const psy::in<Real>& exner,
                               const psy::in_operator<Real>& mu_cd, const psy::in_operator<Real>& grad,
                               const psy::in<Real>& norm_u, const Real& const_u) const {
    const int nlayers = col.nlayers, ndf_w2h = wind_uv.ndf(), ndf_w2v = wind_w.ndf();
    for (int df = 0; df < ndf_w2h; ++df)
      for (int k = 0; k < nlayers; ++k) lhs_uv(df, k) = -const_u * norm_u(df, k) * grad(k, df, 0) * exner(0, k);
    for (int df2 = 0; df2 < ndf_w2h; ++df2)
      for (int df = 0; df < ndf_w2h; ++df)
        for (int k = 0; k < nlayers; ++k)
          lhs_uv(df, k) = lhs_uv(df, k) + norm_u(df, k) * mu_cd(k, df, df2) * wind_uv(df2, k);
    for (int df2 = 0; df2 < ndf_w2v; ++df2)
      for (int df = 0; df < ndf_w2h; ++df)
        for (int k = 0; k < nlayers; ++k)
          lhs_uv(df, k) = lhs_uv(df, k) + norm_u(df, k) * mu_cd(k, df, ndf_w2h + df2) * wind_w(df2, k);
  }
};

// assemble_w2h_from_w2hb_kernel: adds each cell's own face values to the W2H field, so that a shared face gets the
// sum of its two cells' values.
template <class Real>
struct assemble_w2h_from_w2hb_kernel {
  static constexpr const char* name = "assemble_w2h_from_w2hb";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, W2H),                   // field_w2h
                                              field(GH_REAL, GH_READ, psy::W2broken));       // field_w2h_broken
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr bool w2_parts = true;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<Real>& field_w2h,
                               const psy::in<Real>& field_w2h_broken) const {
    for (int df = 0; df < field_w2h.ndf(); ++df)
      for (int k = 0; k < col.nlayers; ++k) field_w2h(df, k) = field_w2h(df, k) + field_w2h_broken(df, k);
  }
};

template <class Real>
struct apply_mixed_wp_operator_kernel {
  static constexpr const char* name = "apply_mixed_wp_operator";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, W2V),             // lhs_w
                                              field(GH_REAL, GH_READWRITE, W3),              // lhs_p
                                              field(GH_REAL, GH_READ, W2H),                  // uv'
                                              field(GH_REAL, GH_READ, W2V),                  // w'
                                              field(GH_REAL, GH_READ, W3),                   // exner'
                                              psy::operator_(GH_REAL, GH_READ, Wtheta, W2),  // Ptheta2
                                              field(GH_REAL, GH_READ, Wtheta),               // Mtheta^-1
                                              psy::operator_(GH_REAL, GH_READ, W2, W2),      // Mu^{c,d}
                                              psy::operator_(GH_REAL, GH_READ, W2, Wtheta),  // P2theta
                                              psy::operator_(GH_REAL, GH_READ, W2, W3),      // grad
                                              field(GH_REAL, GH_READ, W2),                   // norm_u
                                              psy::operator_(GH_REAL, GH_READ, W3, W3),      // m3p
                                              psy::operator_(GH_REAL, GH_READ, W3, W2),      // q32_rho
                                              psy::operator_(GH_REAL, GH_READ, W3, Wtheta),  // p3t
                                              scalar(GH_REAL, GH_READ),                      // const_u
                                              scalar(GH_REAL, GH_READ),                      // const_t
                                              scalar(GH_REAL, GH_READ));                     // const_r
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr std::size_t column_scratch_bytes(const int levels) {
    return lfric::column_array_bytes<Real>(levels);
  }
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<Real>& lhs_w, const psy::inout<Real>& lhs_p,
                               const psy::in<Real>& uv, const psy::in<Real>& w, const psy::in<Real>& exner,
                               const psy::in_operator<Real>& pt2, const psy::in<Real>& mt_inv,
                               const psy::in_operator<Real>& mu_cd, const psy::in_operator<Real>& p2t,
                               const psy::in_operator<Real>& grad, const psy::in<Real>& norm_u,
                               const psy::in_operator<Real>& m3p, const psy::in_operator<Real>& q32_rho,
                               const psy::in_operator<Real>& p3t, const Real& const_u, const Real& const_t,
                               const Real& const_r) const {
    const int nlayers = col.nlayers;
    const auto u_e = [&](const int k, const int df) { return df < 4 ? uv(df, k) : w(df - 4, k); };
    // The theta increment the wind implies, at each level of the column.
    LFRIC_COLUMN_SCRATCH(col);
    LFRIC_COLUMN_ARRAY(Real, t_col, column_levels);
    for (int k = 0; k <= nlayers; ++k) t_col[k] = 0;
    for (int df = 0; df < 6; ++df) {
      for (int k = 0; k < nlayers; ++k) t_col[k] = t_col[k] - pt2(k, 0, df) * u_e(k, df);
      for (int k = 0; k < nlayers; ++k) t_col[k + 1] = t_col[k + 1] - pt2(k, 1, df) * u_e(k, df);
    }
    for (int k = 0; k <= nlayers; ++k) t_col[k] = t_col[k] * mt_inv(0, k) * const_t;

    for (int k = 0; k <= nlayers; ++k) lhs_w(0, k) = 0;
    for (int df = 0; df < 2; ++df)
      for (int k = 0; k < nlayers; ++k)
        lhs_w(df, k) = lhs_w(df, k) + const_u * norm_u(4 + df, k) *
                                          (-p2t(k, 4 + df, 0) * t_col[k] - p2t(k, 4 + df, 1) * t_col[k + 1] -
                                           grad(k, 4 + df, 0) * exner(0, k));
    for (int df2 = 0; df2 < 6; ++df2)
      for (int df = 0; df < 2; ++df)
        for (int k = 0; k < nlayers; ++k)
          lhs_w(df, k) = lhs_w(df, k) + norm_u(4 + df, k) * mu_cd(k, 4 + df, df2) * u_e(k, df2);
    lhs_w(0, 0) = 0;
    lhs_w(1, nlayers - 1) = 0;

    for (int k = 0; k < nlayers; ++k)
      lhs_p(0, k) = m3p(k, 0, 0) * exner(0, k) - p3t(k, 0, 0) * t_col[k] - p3t(k, 0, 1) * t_col[k + 1];
    for (int df = 0; df < 6; ++df)
      for (int k = 0; k < nlayers; ++k) lhs_p(0, k) = lhs_p(0, k) + const_r * q32_rho(k, 0, df) * u_e(k, df);
  }
};

// apply_mixed_lu_operator_kernel: the wind rows of the mixed operator when
// the wind is one W2 field and theta is kept explicitly.
template <class Real>
struct apply_mixed_lu_operator_kernel {
  static constexpr const char* name = "apply_mixed_lu_operator";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, W2),                    // lhs_u
                                              field(GH_REAL, GH_READ, W2),                   // u'
                                              field(GH_REAL, GH_READ, Wtheta),               // theta'
                                              field(GH_REAL, GH_READ, W3),                   // exner'
                                              psy::operator_(GH_REAL, GH_READ, W2, W2),      // Mu^{c,d}
                                              psy::operator_(GH_REAL, GH_READ, W2, Wtheta),  // P2theta
                                              psy::operator_(GH_REAL, GH_READ, W2, W3),      // grad
                                              field(GH_REAL, GH_READ, W2),                   // norm_u
                                              scalar(GH_REAL, GH_READ));                     // const_u
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr std::size_t column_scratch_bytes(const int levels) {
    return lfric::column_array_bytes<Real>(levels);
  }
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<Real>& lhs_u, const psy::in<Real>& u,
                               const psy::in<Real>& theta, const psy::in<Real>& exner,
                               const psy::in_operator<Real>& mu_cd, const psy::in_operator<Real>& p2t,
                               const psy::in_operator<Real>& grad, const psy::in<Real>& norm_u,
                               const Real& const_u) const {
    const int nlayers = col.nlayers;
    for (int df1 = 0; df1 < lhs_u.ndf(); ++df1) {
      LFRIC_COLUMN_SCRATCH(col);
      LFRIC_COLUMN_ARRAY(Real, lhs_t, column_levels);
      for (int k = 0; k < nlayers; ++k) lhs_t[k] = 0;
      for (int df2 = 0; df2 < u.ndf(); ++df2)
        for (int k = 0; k < nlayers; ++k) lhs_t[k] = lhs_t[k] + mu_cd(k, df1, df2) * u(df2, k);
      for (int df2 = 0; df2 < theta.ndf(); ++df2)
        for (int k = 0; k < nlayers; ++k) lhs_t[k] = lhs_t[k] - const_u * p2t(k, df1, df2) * theta(df2, k);
      for (int df2 = 0; df2 < exner.ndf(); ++df2)
        for (int k = 0; k < nlayers; ++k) lhs_t[k] = lhs_t[k] - const_u * grad(k, df1, df2) * exner(df2, k);
      for (int k = 0; k < nlayers; ++k) lhs_u(df1, k) = lhs_u(df1, k) + norm_u(df1, k) * lhs_t[k];
    }
  }
};

// apply_elim_mixed_lp_operator_kernel: the pressure rows of the mixed
// operator with theta eliminated discretely: three MATMULs of a row of an
// operator with a vector.
template <class Real>
struct apply_elim_mixed_lp_operator_kernel {
  static constexpr const char* name = "apply_elim_mixed_lp_operator";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),                  // lhs_exner
                                              field(GH_REAL, GH_READ, Wtheta),               // theta'
                                              field(GH_REAL, GH_READ, W2),                   // u'
                                              field(GH_REAL, GH_READ, W3),                   // exner'
                                              psy::operator_(GH_REAL, GH_READ, W3, W3),      // M3^exner
                                              psy::operator_(GH_REAL, GH_READ, W3, W2),      // Q32_rho
                                              psy::operator_(GH_REAL, GH_READ, W3, Wtheta),  // P3theta
                                              scalar(GH_REAL, GH_READ));                     // const_r
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<Real>& lhs_exner, const psy::in<Real>& theta,
                               const psy::in<Real>& u, const psy::in<Real>& exner,
                               const psy::in_operator<Real>& m3p, const psy::in_operator<Real>& q32_rho,
                               const psy::in_operator<Real>& p3t, const Real& const_r) const {
    namespace coords = lfric::coords;
    for (int k = 0; k < col.nlayers; ++k)
      for (int df = 0; df < lhs_exner.ndf(); ++df) {
        Real a = 0, b = 0, c = 0;
        for (int l = 0; l < exner.ndf(); ++l) a = coords::matmul_step(a, m3p(k, df, l), exner(l, k));
        for (int l = 0; l < theta.ndf(); ++l) b = coords::matmul_step(b, p3t(k, df, l), theta(l, k));
        for (int l = 0; l < u.ndf(); ++l) c = coords::matmul_step(c, q32_rho(k, df, l), u(l, k));
        lhs_exner(df, k) = a - b + const_r * c;
      }
  }
};

// apply_analytic_q32_rhs_kernel: the pressure right-hand side's correction
// (tau_r q32_rho + tau_t q32_theta) rhs_u.
template <class Real>
struct apply_analytic_q32_rhs_kernel {
  static constexpr const char* name = "apply_analytic_q32_rhs";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),                  // rhs
                                              field(GH_REAL, GH_READ, W2),                   // rhs_u
                                              psy::operator_(GH_REAL, GH_READ, W3, W2),      // q32_rho
                                              psy::operator_(GH_REAL, GH_READ, W3, W2),      // q32_theta
                                              scalar(GH_REAL, GH_READ),                      // const_r
                                              scalar(GH_REAL, GH_READ));                     // const_t
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<Real>& rhs, const psy::in<Real>& rhs_u,
                               const psy::in_operator<Real>& q_rho, const psy::in_operator<Real>& q_theta,
                               const Real& const_r, const Real& const_t) const {
    for (int df1 = 0; df1 < rhs.ndf(); ++df1)
      for (int k = 0; k < col.nlayers; ++k) rhs(df1, k) = 0;
    for (int df2 = 0; df2 < rhs_u.ndf(); ++df2)
      for (int df1 = 0; df1 < rhs.ndf(); ++df1)
        for (int k = 0; k < col.nlayers; ++k)
          rhs(df1, k) = rhs(df1, k) + const_r * q_rho(k, df1, df2) * rhs_u(df2, k) +
                        const_t * q_theta(k, df1, df2) * rhs_u(df2, k);
  }
};

// opt_apply_variable_hx_kernel: apply_variable_hx for lowest order with the
// vertical-only theta increment (the optimised set-up), plus the pressure
// right-hand side rp.
template <class Real>
struct opt_apply_variable_hx_kernel {
  static constexpr const char* name = "opt_apply_variable_hx";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),                  // lhs
                                              field(GH_REAL, GH_READ, W2),                   // x
                                              field(GH_REAL, GH_READ, Wtheta),               // mt_inv
                                              field(GH_REAL, GH_READ, W3),                   // pressure
                                              psy::operator_(GH_REAL, GH_READ, W3, W2),      // div
                                              psy::operator_(GH_REAL, GH_READ, W3, Wtheta),  // p3t
                                              psy::operator_(GH_REAL, GH_READ, Wtheta, W2),  // pt2
                                              psy::operator_(GH_REAL, GH_READ, W3, W3),      // m3
                                              scalar(GH_REAL, GH_READ),                      // const_div
                                              scalar(GH_REAL, GH_READ),                      // const_theta
                                              field(GH_REAL, GH_READ, W3));                  // rp
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<Real>& lhs, const psy::in<Real>& x,
                               const psy::in<Real>& mt_inv, const psy::in<Real>& pressure,
                               const psy::in_operator<Real>& div, const psy::in_operator<Real>& p3t,
                               const psy::in_operator<Real>& pt2, const psy::in_operator<Real>& m3,
                               const Real& const_div, const Real& const_theta, const psy::in<Real>& rp) const {
    const int nlayers = col.nlayers;
    for (int k = 0; k < nlayers; ++k) {
      // The theta increment at the bottom and top of the cell: each level
      // takes the vertical wind of the cells below and above it.
      Real t_e1, t_e2;
      if (k == 0)
        t_e1 = mt_inv(0, k) * p3t(k, 0, 0) * (pt2(k, 0, 4) * x(4, k) + pt2(k, 0, 5) * x(5, k));
      else
        t_e1 = mt_inv(0, k) * p3t(k, 0, 0) *
               (pt2(k, 0, 4) * x(4, k) + pt2(k - 1, 1, 4) * x(4, k - 1) + pt2(k, 0, 5) * x(5, k) +
                pt2(k - 1, 1, 5) * x(5, k - 1));
      if (k == nlayers - 1)
        t_e2 = mt_inv(1, k) * p3t(k, 0, 1) * (pt2(k, 1, 4) * x(4, k) + pt2(k, 1, 5) * x(5, k));
      else
        t_e2 = mt_inv(1, k) * p3t(k, 0, 1) *
               (pt2(k, 1, 4) * x(4, k) + pt2(k + 1, 0, 4) * x(4, k + 1) + pt2(k, 1, 5) * x(5, k) +
                pt2(k + 1, 0, 5) * x(5, k + 1));
      const Real div_u = div(k, 0, 0) * x(0, k) + div(k, 0, 1) * x(1, k) + div(k, 0, 2) * x(2, k) +
                         div(k, 0, 3) * x(3, k) + div(k, 0, 4) * x(4, k) + div(k, 0, 5) * x(5, k);
      lhs(0, k) = m3(k, 0, 0) * pressure(0, k) + const_div * div_u + const_theta * (t_e1 + t_e2) + rp(0, k);
    }
  }
};

// schur_backsub_kernel: the wind that goes with the pressure just solved for,
// split into its horizontal and vertical parts; masked for limited-area runs.
template <class Real>
struct schur_backsub_kernel {
  static constexpr const char* name = "schur_backsub";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, W2H),                 // lhs_h
                                              field(GH_REAL, GH_READWRITE, W2V),           // lhs_v
                                              field(GH_REAL, GH_READ, W2),                 // rhs
                                              field(GH_REAL, GH_READ, W3),                 // exner_inc
                                              psy::operator_(GH_REAL, GH_READ, W2, W3),    // div
                                              field(GH_REAL, GH_READ, W2),                 // norm
                                              scalar(GH_LOGICAL, GH_READ),                 // lam
                                              field(GH_REAL, GH_READ, W2));                // mask
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<Real>& lhs_h, const psy::inout<Real>& lhs_v,
                               const psy::in<Real>& rhs, const psy::in<Real>& exner_inc,
                               const psy::in_operator<Real>& div, const psy::in<Real>& norm, const bool& lam,
                               const psy::in<Real>& mask) const {
    const int nlayers = col.nlayers, ndfh = lhs_h.ndf(), ndfv = lhs_v.ndf();
    for (int df = 0; df < ndfh; ++df) {
      for (int k = 0; k < nlayers; ++k) lhs_h(df, k) = lhs_h(df, k) + Real(0.5) * rhs(df, k);
      for (int k = 0; k < nlayers; ++k) lhs_h(df, k) = lhs_h(df, k) + div(k, df, 0) * exner_inc(0, k) * norm(df, k);
    }
    for (int k = 0; k <= nlayers; ++k) lhs_v(0, k) = rhs(ndfh, k);
    for (int df = 0; df < ndfv; ++df)
      for (int k = 0; k < nlayers; ++k)
        lhs_v(df, k) = lhs_v(df, k) + div(k, ndfh + df, 0) * exner_inc(0, k) * norm(ndfh + df, k);
    lhs_v(0, 0) = 0;
    lhs_v(1, nlayers - 1) = 0;
    if (lam) {
      for (int df = 0; df < ndfh; ++df)
        for (int k = 0; k < nlayers; ++k) lhs_h(df, k) = lhs_h(df, k) * mask(df, k);
      for (int df = 0; df < ndfv; ++df)
        for (int k = 0; k < nlayers; ++k) lhs_v(df, k) = lhs_v(df, k) * mask(ndfh + df, k);
    }
  }
};

// rhs_project_eos_kernel: the equation-of-state residual projected onto W3,
// 1 - p0 exner^((1-kappa)/kappa) / (rd rho theta_vd), by quadrature.
// `transform` stands in for the kernel's geometry, topology, coord_system and
// scaled_radius.
struct rhs_project_eos_kernel {
  static constexpr const char* name = "rhs_project_eos";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),                            // rhs_eos
                                              field(GH_REAL, GH_READ, W3),                             // exner
                                              field(GH_REAL, GH_READ, W3),                             // rho
                                              field(GH_REAL, GH_READ, Wtheta),                         // theta
                                              field(GH_REAL, GH_READ, Wtheta),                         // moist_dyn_gas
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),         // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),     // panel_id
                                              scalar(GH_REAL, GH_READ),                                // kappa
                                              scalar(GH_REAL, GH_READ),                                // rd
                                              scalar(GH_REAL, GH_READ));                               // p_zero
  static constexpr auto meta_funcs = psy::funcs(psy::func(W3, GH_BASIS), psy::func(Wtheta, GH_BASIS),
                                                psy::func(ANY_SPACE(9), GH_BASIS, GH_DIFF_BASIS));
  static constexpr auto gh_shape = GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& rhs_eos, const psy::in<>& exner,
                               const psy::in<>& rho, const psy::in<>& theta, const psy::in<>& moist_dyn_gas,
                               const psy::in_vector<3>& chi, const psy::in<>& panel_id, const r_def& kappa,
                               const r_def& rd, const r_def& p_zero, const psy::Basis& w3_basis,
                               const psy::Basis& wt_basis, const psy::Basis& chi_basis,
                               const psy::Basis& chi_diff_basis, const psy::Quadrature& qr) const {
    namespace coords = lfric::coords;
    constexpr int max_ndf = 12;
    const int ndf_w3 = rhs_eos.ndf(), ndf_wt = theta.ndf(), ndf_chi = chi.ndf();
    const int nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    const int ipanel = static_cast<int>(panel_id(0, 0));
    const r_def p0_over_rd = p_zero / rd, onemk_over_k = (1.0 - kappa) / kappa;
    r_def chi1_e[lfric::kernels::max_ndf_chi], chi2_e[lfric::kernels::max_ndf_chi], chi3_e[lfric::kernels::max_ndf_chi];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
      }
      r_def theta_vd_e[max_ndf], exner_e[max_ndf], rho_e[max_ndf];
      for (int df = 0; df < ndf_wt; ++df) theta_vd_e[df] = theta(df, k) * moist_dyn_gas(df, k);
      for (int df = 0; df < ndf_w3; ++df) {
        exner_e[df] = exner(df, k);
        rho_e[df] = rho(df, k);
        rhs_eos(df, k) = 0.0;
      }
      for (int qp2 = 0; qp2 < nqp_v; ++qp2)
        for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
          const int p = qp1 + qp2 * nqp_h;
          r_def jac[3][3], dj;
          coords::quadrature_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, chi_basis,
                                                 chi_diff_basis, p, jac, dj);
          r_def theta_vd_quad = 0.0;
          for (int df = 0; df < ndf_wt; ++df) theta_vd_quad = theta_vd_quad + theta_vd_e[df] * wt_basis(0, df, p);
          r_def exner_quad = 0.0, rho_quad = 0.0;
          for (int df = 0; df < ndf_w3; ++df) {
            exner_quad = exner_quad + exner_e[df] * w3_basis(0, df, p);
            rho_quad = rho_quad + rho_e[df] * w3_basis(0, df, p);
          }
          r_def eos = 1.0 - (p0_over_rd * psy::pow(exner_quad, onemk_over_k)) / (rho_quad * theta_vd_quad);
          eos = qr.wqp_h(qp1) * qr.wqp_v(qp2) * dj * eos;
          for (int df = 0; df < ndf_w3; ++df) rhs_eos(df, k) = rhs_eos(df, k) - w3_basis(0, df, p) * eos;
        }
    }
  }
};

// dg_inc_matrix_vector_kernel: lhs += op x, for an lhs with no dofs shared
// between columns.
template <class Real>
struct dg_inc_matrix_vector_kernel {
  static constexpr const char* name = "dg_inc_matrix_vector";
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_READWRITE, ANY_DISCONTINUOUS_SPACE(1)),                         // lhs
                field(GH_REAL, GH_READ, ANY_SPACE(1)),                                            // x
                psy::operator_(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1), ANY_SPACE(1)));      // matrix
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<Real>& lhs, const psy::in<Real>& x,
                               const psy::in_operator<Real>& matrix) const {
    for (int df2 = 0; df2 < x.ndf(); ++df2)
      for (int df = 0; df < lhs.ndf(); ++df)
        for (int k = 0; k < col.nlayers; ++k) lhs(df, k) = lhs(df, k) + matrix(k, df, df2) * x(df2, k);
  }
};

// rhs_sample_eos_kernel: how far the state is from satisfying the equation
// of state, at the W3 nodes.
struct rhs_sample_eos_kernel {
  static constexpr const char* name = "rhs_sample_eos";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),   // rhs_eos
                                              field(GH_REAL, GH_READ, W3),    // exner
                                              field(GH_REAL, GH_READ, W3),    // rho
                                              field(GH_REAL, GH_READ, Wtheta),  // theta
                                              field(GH_REAL, GH_READ, Wtheta),  // moist_dyn_gas
                                              scalar(GH_REAL, GH_READ),       // kappa
                                              scalar(GH_REAL, GH_READ),       // rd
                                              scalar(GH_REAL, GH_READ));      // p_zero
  static constexpr auto meta_funcs = psy::funcs(psy::func(W3, GH_BASIS), psy::func(Wtheta, GH_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& rhs_eos, const psy::in<>& exner,
                               const psy::in<>& rho, const psy::in<>& theta, const psy::in<>& moist_dyn_gas,
                               const r_def& kappa, const r_def& rd, const r_def& p_zero, const psy::Basis& w3_basis,
                               const psy::Basis& wt_basis) const {
    const int ndf_w3 = rhs_eos.ndf(), ndf_wt = theta.ndf();
    const r_def p0_over_rd = p_zero / rd;
    const r_def onemk_over_k = (1.0 - kappa) / kappa;
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df3 = 0; df3 < ndf_w3; ++df3) rhs_eos(df3, k) = 0.0;
      for (int df = 0; df < ndf_w3; ++df) {
        r_def theta_vd_cell = 0.0, exner_cell = 0.0, rho_cell = 0.0;
        for (int dft = 0; dft < ndf_wt; ++dft)
          theta_vd_cell = theta_vd_cell + (theta(dft, k) * moist_dyn_gas(dft, k)) * wt_basis(0, dft, df);
        for (int df3 = 0; df3 < ndf_w3; ++df3) {
          exner_cell = exner_cell + exner(df3, k) * w3_basis(0, df3, df);
          rho_cell = rho_cell + rho(df3, k) * w3_basis(0, df3, df);
        }
        rhs_eos(df, k) = rhs_eos(df, k) - (1.0 - (p0_over_rd * psy::pow(exner_cell, onemk_over_k)) /
                                                     (rho_cell * theta_vd_cell));
      }
    }
  }
};

// sample_eos_pressure_kernel: the Exner pressure from the equation of state,
// from density and (moist) potential temperature at the W3 nodes. The
// constants Rd, p_zero and kappa, which the Fortran takes from
// planet_config_mod, are members.
struct sample_eos_pressure_kernel {
  static constexpr const char* name = "sample_eos_pressure";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),     // exner
                                              field(GH_REAL, GH_READ, W3),      // rho
                                              field(GH_REAL, GH_READ, Wtheta),  // theta
                                              field(GH_REAL, GH_READ, Wtheta),  // moist_dyn_gas
                                              scalar(GH_INTEGER, GH_READ),      // level_bot
                                              scalar(GH_INTEGER, GH_READ));     // level_top
  static constexpr auto meta_funcs = psy::funcs(psy::func(W3, GH_BASIS), psy::func(Wtheta, GH_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;
  r_def rd, p_zero, kappa;

  LFRIC_KERNEL void operator()(const psy::Column&, const psy::out<>& exner, const psy::in<>& rho,
                               const psy::in<>& theta, const psy::in<>& moist_dyn_gas, const int& level_bot,
                               const int& level_top, const psy::Basis& w3_basis, const psy::Basis& wt_basis) const {
    const int ndf_w3 = exner.ndf(), ndf_wt = theta.ndf();
    for (int k = level_bot; k <= level_top; ++k) {
      for (int df = 0; df < ndf_w3; ++df) {
        r_def rho_cell = 0.0, theta_vd_cell = 0.0;
        for (int df3 = 0; df3 < ndf_w3; ++df3) rho_cell = rho_cell + rho(df3, k) * w3_basis(0, df3, df);
        for (int dft = 0; dft < ndf_wt; ++dft)
          theta_vd_cell = theta_vd_cell + (theta(dft, k) * moist_dyn_gas(dft, k)) * wt_basis(0, dft, df);
        // calc_exner_pointwise
        exner(df, k) = psy::pow(rd * rho_cell * theta_vd_cell / p_zero, kappa / (1.0 - kappa));
      }
    }
  }
};

}  // namespace gungho_model::sik
