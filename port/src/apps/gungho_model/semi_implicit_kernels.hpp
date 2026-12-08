// Kernels of the semi-implicit time step that work on fields alone (see
// semi_implicit.cpp): each a functor carrying the Fortran kernel's metadata,
// with an operator() for one column, run by psy::invoke.
#pragma once

#include <Kokkos_Core.hpp>

#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"

namespace gungho_model::sik {

using lfric::r_def;
namespace psy = lfric::psy;
using psy::CELL_COLUMN;
using psy::CROSS2D;
using psy::GH_BASIS;
using psy::GH_EVALUATOR;
using psy::GH_INC;
using psy::GH_INTEGER;
using psy::GH_LOGICAL;
using psy::GH_READ;
using psy::GH_REAL;
using psy::GH_WRITE;
using psy::STENCIL;
using psy::W2;
using psy::W3;
using psy::Wtheta;
using psy::field;
using psy::field_vector;
using psy::scalar;

inline constexpr int max_layers = 512;  // the longest column tri_solve_kernel can solve

// tri_solve_kernel: the tridiagonal solver (Thomas algorithm) of the
// pressure preconditioner, column by column.
template <class Real>
struct tri_solve_kernel {
  static constexpr const char* name = "tri_solve";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),                // y
                                              field(GH_REAL, GH_READ, W3),                 // x
                                              field_vector<3>(GH_REAL, GH_READ, W3));      // tri_0, tri_plus, tri_minus
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<Real>& y, const psy::in<Real>& x,
                               const psy::in_vector<3, Real>& tri) const {
    const int nlayers = col.nlayers;
    Real x_new[max_layers], tri_plus_new[max_layers];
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
        rhs_eos(df, k) = rhs_eos(df, k) - (1.0 - (p0_over_rd * Kokkos::pow(exner_cell, onemk_over_k)) /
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
        exner(df, k) = Kokkos::pow(rd * rho_cell * theta_vd_cell / p_zero, kappa / (1.0 - kappa));
      }
    }
  }
};

}  // namespace gungho_model::sik
