// Column-assembled operators: ports of the LFRic "columnwise_operators"
// kernels, and the functions that run them over the mesh. All work in solver
// precision, as LFRic's do.
//
// Rows and columns of the banded matrices are numbered from one inside the
// kernels, as in the Fortran, because the band limits are formulas in those
// numbers; only the storage index is zero-based.
#pragma once

#include <Kokkos_Core.hpp>

#include <stdexcept>

#include "infrastructure/columnwise_operator.hpp"
#include "infrastructure/field.hpp"
#include "infrastructure/operator.hpp"
#include "infrastructure/psy.hpp"
#include "components/science/operators.hpp"

namespace lfric::kernels {

namespace psy = lfric::psy;

// The ANY_SPACE_n labels of the kernels below.
inline constexpr psy::SpaceId as1 = psy::ANY_SPACE(1), as2 = psy::ANY_SPACE(2), as3 = psy::ANY_SPACE(3);

// Port of transpose_matrix_kernel_mod: mat_out = each cell's matrix of mat_in, transposed.
template <class Real>
struct transpose_matrix_kernel {
  static constexpr const char* name = "transpose_matrix";
  static constexpr auto meta_args = psy::args(psy::operator_(psy::GH_REAL, psy::GH_READ, as1, as2),    // mat_in
                                              psy::operator_(psy::GH_REAL, psy::GH_WRITE, as2, as1));  // mat_out
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::in_operator<Real>& mat_in,
                               const psy::out_operator<Real>& mat_out) const {
    const int ndf1 = mat_in.ndf_to(), ndf2 = mat_in.ndf_from();
    for (int k = 0; k < col.nlayers; ++k)
      for (int df1 = 0; df1 < ndf1; ++df1)
        for (int df2 = 0; df2 < ndf2; ++df2) mat_out(k, df2, df1) = mat_in(k, df1, df2);
  }
};

// Port of enforce_operator_bc_kernel_mod: zeroes the operator's rows for dofs on the bottom and top of the domain
// (PSyclone passes it the boundary_dofs of the "to" space).
template <class Real>
struct enforce_operator_bc_kernel {
  static constexpr const char* name = "enforce_operator_bc";
  static constexpr auto meta_args = psy::args(psy::operator_(psy::GH_REAL, psy::GH_READWRITE, as1, as2));  // op
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout_operator<Real>& op,
                               const psy::BoundaryDofs& boundary_value) const {
    const int ndf1 = op.ndf_to(), ndf2 = op.ndf_from();
    for (int side = 0; side < 2; ++side) {
      const int k = side == 0 ? 0 : col.nlayers - 1;
      for (int df = 0; df < ndf1; ++df)
        for (int df2 = 0; df2 < ndf2; ++df2) op(k, df, df2) = op(k, df, df2) * static_cast<Real>(boundary_value(df, side));
    }
  }
};

template <class C>
KOKKOS_INLINE_FUNCTION void columnwise_zero(const C& c) {
  for (int i = 0; i < c.nrow; ++i)
    for (int b = 0; b < c.bandwidth; ++b) c(i, b) = 0;
}

// Port of columnwise_op_asm_kernel_mod: assemble a cell-local operator into the column's banded matrix.
struct columnwise_op_asm_kernel {
  static constexpr const char* name = "columnwise_op_asm";
  static constexpr auto meta_args =
      psy::args(psy::operator_(psy::GH_REAL, psy::GH_READ, as1, as2),                // local_stencil
                psy::columnwise_operator(psy::GH_REAL, psy::GH_WRITE, as1, as2));  // columnwise_matrix
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::in_operator<r_solver>& local_stencil,
                               const psy::out_columnwise_operator<>& c) const {
    columnwise_zero(c);
    const int ndf_to = local_stencil.ndf_to(), ndf_from = local_stencil.ndf_from();
    for (int k = 0; k < col.nlayers; ++k)
      for (int df1 = 0; df1 < ndf_to; ++df1) {
        const int i = c.banded_to(df1, k);
        const int j_minus = c.j_minus(i);
        for (int df2 = 0; df2 < ndf_from; ++df2) {
          const int j = c.banded_from(df2, k);
          c(i - 1, j - j_minus) = c(i - 1, j - j_minus) + local_stencil(k, df1, df2);
        }
      }
  }
};

// Port of columnwise_op_asm_m2v_lumped_inv_krnl_mod: the inverse of the diagonal of a (vertical velocity) mass
// matrix, as a diagonal column matrix.
struct columnwise_op_asm_m2v_lumped_inv_kernel {
  static constexpr const char* name = "columnwise_op_asm_m2v_lumped_inv";
  static constexpr auto meta_args =
      psy::args(psy::operator_(psy::GH_REAL, psy::GH_READ, as1, as1),                // local_stencil
                psy::columnwise_operator(psy::GH_REAL, psy::GH_WRITE, as1, as1));  // columnwise_matrix
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::in_operator<r_solver>& local_stencil,
                               const psy::out_columnwise_operator<>& c) const {
    columnwise_zero(c);
    const int ndf = local_stencil.ndf_to();
    for (int k = 0; k < col.nlayers; ++k)
      for (int df1 = 0; df1 < ndf; ++df1) {
        const int i = c.banded_to(df1, k);
        c(i - 1, 0) = c(i - 1, 0) + local_stencil(k, df1, df1);
      }
    for (int i = 0; i < c.nrow; ++i)
      for (int b = 0; b < c.bandwidth; ++b)
        if (c(i, b) != r_solver(0)) c(i, b) = r_solver(1) / c(i, b);
  }
};

// Port of columnwise_op_asm_diag_hmht_kernel_mod: assemble D_h diag(M_2h)^-1 D_h^T, the horizontal part of the
// Helmholtz operator.
struct columnwise_op_asm_diag_hmht_kernel {
  static constexpr const char* name = "columnwise_op_asm_diag_hmht";
  static constexpr auto meta_args =
      psy::args(psy::operator_(psy::GH_REAL, psy::GH_READ, as1, as2),                // local_stencil_Dh
                psy::operator_(psy::GH_REAL, psy::GH_READ, as2, as2),                // local_stencil_M2h
                psy::columnwise_operator(psy::GH_REAL, psy::GH_WRITE, as1, as1));  // columnwise_matrix
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::in_operator<r_solver>& dh,
                               const psy::in_operator<r_solver>& m2h, const psy::out_columnwise_operator<>& c) const {
    columnwise_zero(c);
    const int ndf_w3 = dh.ndf_to(), ndf_w2h = dh.ndf_from();
    for (int k = 0; k < col.nlayers; ++k)
      for (int df1 = 0; df1 < ndf_w3; ++df1) {
        const int i = c.banded_to(df1, k);
        const int j_minus = c.j_minus(i);
        for (int df2 = 0; df2 < ndf_w3; ++df2) {
          r_solver tmp = 0;
          for (int df3 = 0; df3 < ndf_w2h; ++df3) {
            const r_solver term = dh(k, df1, df3) * dh(k, df2, df3) / m2h(k, df3, df3);
            tmp = tmp + term;
          }
          const int j = c.banded_to(df2, k);
          c(i - 1, j - j_minus) = c(i - 1, j - j_minus) + tmp;
        }
      }
  }
};

// Port of columnwise_op_mul_kernel_mod: C += A B for one column.
struct columnwise_op_mul_kernel {
  static constexpr const char* name = "columnwise_op_mul";
  static constexpr auto meta_args =
      psy::args(psy::columnwise_operator(psy::GH_REAL, psy::GH_READ, as1, as2),        // A
                psy::columnwise_operator(psy::GH_REAL, psy::GH_READ, as2, as3),        // B
                psy::columnwise_operator(psy::GH_REAL, psy::GH_READWRITE, as1, as3));  // C
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column&, const psy::in_columnwise_operator<>& a,
                               const psy::in_columnwise_operator<>& b, const psy::out_columnwise_operator<>& c) const {
    for (int i = 1; i <= c.nrow; ++i) {
      const int j_minus_a = a.j_minus(i), j_plus_a = a.j_plus(i);
      const int j_minus_c = c.j_minus(i), j_plus_c = c.j_plus(i);
      const int j_first = j_minus_c > 1 ? j_minus_c : 1, j_last = j_plus_c < c.ncol ? j_plus_c : c.ncol;
      const int l_first = j_minus_a > 1 ? j_minus_a : 1, l_last = j_plus_a < a.ncol ? j_plus_a : a.ncol;
      for (int j = j_first; j <= j_last; ++j) {
        r_solver entry = 0;
        for (int l = l_first; l <= l_last; ++l) {
          const int j_minus_b = b.j_minus(l), j_plus_b = b.j_plus(l);
          if (j_minus_b <= j && j <= j_plus_b) {
            const r_solver product = a(i - 1, l - j_minus_a) * b(l - 1, j - j_minus_b);
            entry = entry + product;
          }
        }
        c(i - 1, j - j_minus_c) = c(i - 1, j - j_minus_c) + entry;
      }
    }
  }
};

// Port of columnwise_op_scaledadd_kernel_mod: C = alpha A + beta B.
struct columnwise_op_scaledadd_kernel {
  static constexpr const char* name = "columnwise_op_scaledadd";
  static constexpr auto meta_args =
      psy::args(psy::columnwise_operator(psy::GH_REAL, psy::GH_READ, as1, as2),   // A
                psy::columnwise_operator(psy::GH_REAL, psy::GH_READ, as1, as2),   // B
                psy::columnwise_operator(psy::GH_REAL, psy::GH_WRITE, as1, as2),  // C
                psy::scalar(psy::GH_REAL, psy::GH_READ),                          // alpha
                psy::scalar(psy::GH_REAL, psy::GH_READ));                         // beta
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column&, const psy::in_columnwise_operator<>& a,
                               const psy::in_columnwise_operator<>& b, const psy::out_columnwise_operator<>& c,
                               const r_solver alpha, const r_solver beta) const {
    columnwise_zero(c);
    for (int i = 1; i <= a.nrow; ++i) {
      const int j_minus_a = a.j_minus(i), j_plus_a = a.j_plus(i);
      const int j_minus_b = b.j_minus(i), j_plus_b = b.j_plus(i);
      const int j_minus_c = c.j_minus(i);
      for (int j = (j_minus_a > 1 ? j_minus_a : 1); j <= (j_plus_a < a.ncol ? j_plus_a : a.ncol); ++j) {
        const r_solver scaled = alpha * a(i - 1, j - j_minus_a);
        c(i - 1, j - j_minus_c) = c(i - 1, j - j_minus_c) + scaled;
      }
      for (int j = (j_minus_b > 1 ? j_minus_b : 1); j <= (j_plus_b < a.ncol ? j_plus_b : a.ncol); ++j) {
        const r_solver scaled = beta * b(i - 1, j - j_minus_b);
        c(i - 1, j - j_minus_c) = c(i - 1, j - j_minus_c) + scaled;
      }
    }
  }
};

// Port of columnwise_op_appinv_kernel_mod: lhs = A^-1 x for a tridiagonal A, by the Thomas algorithm. The Fortran's
// automatic arrays c_prime and d_prime are rows of work views (cell, row) held by the kernel object.
struct columnwise_op_appinv_kernel {
  static constexpr const char* name = "columnwise_op_appinv";
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_INC, as1),                              // lhs
                psy::field(psy::GH_REAL, psy::GH_READ, as1),                             // x
                psy::columnwise_operator(psy::GH_REAL, psy::GH_READ, as1, as1));       // columnwise_matrix
  static constexpr auto operates_on = psy::CELL_COLUMN;
  lfric::View<r_solver**> c_prime, d_prime;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<r_solver>& lhs, const psy::in<r_solver>& x,
                               const psy::in_columnwise_operator<>& a) const {
    const int cell = col.cell, nrow = a.nrow;
    const int first = lhs.index(0);
    for (int i = 0; i < nrow; ++i) {
      const int mu_i = first + a.indirection_to(i) - 1;
      if (i == 0) {
        const r_solver inv_denom = r_solver(1) / a(i, 1);
        c_prime(cell, i) = inv_denom * a(i, 2);
        d_prime(cell, i) = inv_denom * x.dof(mu_i);
      } else {
        const r_solver lower_times_c = a(i, 0) * c_prime(cell, i - 1);
        const r_solver inv_denom = r_solver(1) / (a(i, 1) - lower_times_c);
        if (i < nrow - 1) c_prime(cell, i) = inv_denom * a(i, 2);
        const r_solver lower_times_d = a(i, 0) * d_prime(cell, i - 1);
        d_prime(cell, i) = inv_denom * (x.dof(mu_i) - lower_times_d);
      }
    }
    for (int i = nrow - 1; i >= 0; --i) {
      const int mu_i = first + a.indirection_to(i) - 1;
      if (i < nrow - 1) {
        const r_solver upper = c_prime(cell, i) * d_prime(cell, i + 1);
        d_prime(cell, i) = d_prime(cell, i) - upper;
      }
      lhs.dof(mu_i) = d_prime(cell, i);
    }
  }
};

}  // namespace lfric::kernels

namespace lfric::ops {

template <class Real>
void transpose_matrix(const OperatorT<Real>& in, const OperatorT<Real>& out) {
  psy::invoke(kernels::transpose_matrix_kernel<Real>{}, in, out);
}

template <class Real>
void enforce_operator_bc(const OperatorT<Real>& op) {
  psy::invoke(kernels::enforce_operator_bc_kernel<Real>{}, op);
}

inline void columnwise_op_asm(const SolverOperator& op, const ColumnwiseOperator& cma) {
  psy::invoke(kernels::columnwise_op_asm_kernel{}, op, cma);
}

inline void columnwise_op_asm_m2v_lumped_inv(const SolverOperator& mm_w2v, const ColumnwiseOperator& cma) {
  psy::invoke(kernels::columnwise_op_asm_m2v_lumped_inv_kernel{}, mm_w2v, cma);
}

inline void columnwise_op_asm_diag_hmht(const SolverOperator& div_h, const SolverOperator& mm_w2h,
                                        const ColumnwiseOperator& cma) {
  psy::invoke(kernels::columnwise_op_asm_diag_hmht_kernel{}, div_h, mm_w2h, cma);
}

// c += a b, column by column.
inline void columnwise_op_mul(const ColumnwiseOperator& a, const ColumnwiseOperator& b, const ColumnwiseOperator& c) {
  psy::invoke(kernels::columnwise_op_mul_kernel{}, a, b, c);
}

// c = alpha a + beta b, column by column.
inline void columnwise_op_scaledadd(const ColumnwiseOperator& a, const ColumnwiseOperator& b,
                                    const ColumnwiseOperator& c, const r_solver alpha, const r_solver beta) {
  psy::invoke(kernels::columnwise_op_scaledadd_kernel{}, a, b, c, alpha, beta);
}

// Work space for columnwise_op_appinv, kept between calls.
struct ColumnwiseSolveWork {
  lfric::View<r_solver**> c_prime, d_prime;  // (cell, row)
};

// lhs = a^-1 x for a tridiagonal a (three stored bands). The algorithm's setval_c(lhs, 0) comes first in the
// Fortran (gw_pressure_precon_alg); the caller does it, as before.
inline void columnwise_op_appinv(const SolverField& lhs, const SolverField& x, const ColumnwiseOperator& a,
                                 ColumnwiseSolveWork& work) {
  if (a.view().bandwidth != 3) throw std::runtime_error("columnwise_op_appinv: the operator must be tridiagonal");
  const int ncell = lhs.fs().mesh().last_halo_cell(1), nrow = a.view().nrow;
  if (static_cast<int>(work.c_prime.extent(0)) != ncell || static_cast<int>(work.c_prime.extent(1)) != nrow) {
    work.c_prime = lfric::View<r_solver**>("c_prime", ncell, nrow);
    work.d_prime = lfric::View<r_solver**>("d_prime", ncell, nrow);
  }
  psy::invoke(kernels::columnwise_op_appinv_kernel{work.c_prime, work.d_prime}, lhs, x, a);
}

}  // namespace lfric::ops
