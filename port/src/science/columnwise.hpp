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
#include "science/operators.hpp"

namespace lfric::kernels {

using ConstSolverMatrix = Kokkos::View<const r_solver***>;
using BandedDofmap = Kokkos::View<const int**>;

KOKKOS_INLINE_FUNCTION void columnwise_zero(const int cell, const ColumnwiseView& c) {
  for (int i = 0; i < c.nrow; ++i)
    for (int b = 0; b < c.bandwidth; ++b) c.matrix(cell, i, b) = 0;
}

// Port of columnwise_op_asm_kernel_code: assemble a cell-local operator into
// the column's banded matrix.
KOKKOS_INLINE_FUNCTION void columnwise_op_asm_kernel_code(const int cell, const int nlayers,
                                                          const ConstSolverMatrix& local_stencil,
                                                          const ColumnwiseView& c, const int ndf_to,
                                                          const BandedDofmap& banded_to, const int ndf_from,
                                                          const BandedDofmap& banded_from) {
  columnwise_zero(cell, c);
  for (int k = 0; k < nlayers; ++k) {
    const int ik = cell * nlayers + k;
    for (int df1 = 0; df1 < ndf_to; ++df1) {
      const int i = banded_to(df1, k);
      const int j_minus = c.j_minus(i);
      for (int df2 = 0; df2 < ndf_from; ++df2) {
        const int j = banded_from(df2, k);
        c.matrix(cell, i - 1, j - j_minus) = c.matrix(cell, i - 1, j - j_minus) + local_stencil(ik, df1, df2);
      }
    }
  }
}

// Port of columnwise_op_asm_m2v_lumped_inv_krnl_code: the inverse of the
// diagonal of a (vertical velocity) mass matrix, as a diagonal column matrix.
KOKKOS_INLINE_FUNCTION void columnwise_op_asm_m2v_lumped_inv_krnl_code(const int cell, const int nlayers,
                                                                       const ConstSolverMatrix& local_stencil,
                                                                       const ColumnwiseView& c, const int ndf,
                                                                       const BandedDofmap& banded) {
  columnwise_zero(cell, c);
  for (int k = 0; k < nlayers; ++k) {
    const int ik = cell * nlayers + k;
    for (int df1 = 0; df1 < ndf; ++df1) {
      const int i = banded(df1, k);
      c.matrix(cell, i - 1, 0) = c.matrix(cell, i - 1, 0) + local_stencil(ik, df1, df1);
    }
  }
  for (int i = 0; i < c.nrow; ++i)
    for (int b = 0; b < c.bandwidth; ++b)
      if (c.matrix(cell, i, b) != r_solver(0)) c.matrix(cell, i, b) = r_solver(1) / c.matrix(cell, i, b);
}

// Port of columnwise_op_asm_diag_hmht_kernel_code: assemble
// D_h diag(M_2h)^-1 D_h^T, the horizontal part of the Helmholtz operator.
KOKKOS_INLINE_FUNCTION void columnwise_op_asm_diag_hmht_kernel_code(const int cell, const int nlayers,
                                                                    const ConstSolverMatrix& local_stencil_Dh,
                                                                    const ConstSolverMatrix& local_stencil_M2h,
                                                                    const ColumnwiseView& c, const int ndf_w3,
                                                                    const BandedDofmap& banded, const int ndf_w2h) {
  columnwise_zero(cell, c);
  for (int k = 0; k < nlayers; ++k) {
    const int ik = cell * nlayers + k;
    for (int df1 = 0; df1 < ndf_w3; ++df1) {
      const int i = banded(df1, k);
      const int j_minus = c.j_minus(i);
      for (int df2 = 0; df2 < ndf_w3; ++df2) {
        r_solver tmp = 0;
        for (int df3 = 0; df3 < ndf_w2h; ++df3) {
          const r_solver term =
              local_stencil_Dh(ik, df1, df3) * local_stencil_Dh(ik, df2, df3) / local_stencil_M2h(ik, df3, df3);
          tmp = tmp + term;
        }
        const int j = banded(df2, k);
        c.matrix(cell, i - 1, j - j_minus) = c.matrix(cell, i - 1, j - j_minus) + tmp;
      }
    }
  }
}

// Port of columnwise_op_mul_kernel_code: C += A B for one column.
KOKKOS_INLINE_FUNCTION void columnwise_op_mul_kernel_code(const int cell, const ColumnwiseView& a,
                                                          const ColumnwiseView& b, const ColumnwiseView& c) {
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
          const r_solver product = a.matrix(cell, i - 1, l - j_minus_a) * b.matrix(cell, l - 1, j - j_minus_b);
          entry = entry + product;
        }
      }
      c.matrix(cell, i - 1, j - j_minus_c) = c.matrix(cell, i - 1, j - j_minus_c) + entry;
    }
  }
}

// Port of columnwise_op_scaledadd_kernel_code: C = alpha A + beta B.
KOKKOS_INLINE_FUNCTION void columnwise_op_scaledadd_kernel_code(const int cell, const ColumnwiseView& a,
                                                                const ColumnwiseView& b, const ColumnwiseView& c,
                                                                const r_solver alpha, const r_solver beta) {
  columnwise_zero(cell, c);
  for (int i = 1; i <= a.nrow; ++i) {
    const int j_minus_a = a.j_minus(i), j_plus_a = a.j_plus(i);
    const int j_minus_b = b.j_minus(i), j_plus_b = b.j_plus(i);
    const int j_minus_c = c.j_minus(i);
    for (int j = (j_minus_a > 1 ? j_minus_a : 1); j <= (j_plus_a < a.ncol ? j_plus_a : a.ncol); ++j) {
      const r_solver scaled = alpha * a.matrix(cell, i - 1, j - j_minus_a);
      c.matrix(cell, i - 1, j - j_minus_c) = c.matrix(cell, i - 1, j - j_minus_c) + scaled;
    }
    for (int j = (j_minus_b > 1 ? j_minus_b : 1); j <= (j_plus_b < a.ncol ? j_plus_b : a.ncol); ++j) {
      const r_solver scaled = beta * b.matrix(cell, i - 1, j - j_minus_b);
      c.matrix(cell, i - 1, j - j_minus_c) = c.matrix(cell, i - 1, j - j_minus_c) + scaled;
    }
  }
}

// Port of columnwise_op_appinv_kernel_code: lhs = A^-1 x for a tridiagonal A,
// by the Thomas algorithm. c_prime and d_prime are work space of one row per
// matrix row for this cell.
template <class Lhs, class X, class Work>
KOKKOS_INLINE_FUNCTION void columnwise_op_appinv_kernel_code(const int cell, const Lhs& lhs, const X& x,
                                                             const ColumnwiseView& a, const Dofmap& map,
                                                             const Kokkos::View<const int*>& indirection,
                                                             const Work& c_prime, const Work& d_prime) {
  const int nrow = a.nrow;
  const int first = map(cell, 0);
  for (int i = 0; i < nrow; ++i) {
    const int mu_i = first + indirection(i) - 1;
    if (i == 0) {
      const r_solver inv_denom = r_solver(1) / a.matrix(cell, i, 1);
      c_prime(cell, i) = inv_denom * a.matrix(cell, i, 2);
      d_prime(cell, i) = inv_denom * x(mu_i);
    } else {
      const r_solver lower_times_c = a.matrix(cell, i, 0) * c_prime(cell, i - 1);
      const r_solver inv_denom = r_solver(1) / (a.matrix(cell, i, 1) - lower_times_c);
      if (i < nrow - 1) c_prime(cell, i) = inv_denom * a.matrix(cell, i, 2);
      const r_solver lower_times_d = a.matrix(cell, i, 0) * d_prime(cell, i - 1);
      d_prime(cell, i) = inv_denom * (x(mu_i) - lower_times_d);
    }
  }
  for (int i = nrow - 1; i >= 0; --i) {
    const int mu_i = first + indirection(i) - 1;
    if (i < nrow - 1) {
      const r_solver upper = c_prime(cell, i) * d_prime(cell, i + 1);
      d_prime(cell, i) = d_prime(cell, i) - upper;
    }
    lhs(mu_i) = d_prime(cell, i);
  }
}

}  // namespace lfric::kernels

namespace lfric::ops {

// out = each cell's matrix of `in`, transposed.
template <class Real>
void transpose_matrix(const OperatorT<Real>& in, const OperatorT<Real>& out) {
  const Kokkos::View<const Real***> m_in = in.matrix();
  const auto m_out = out.matrix();
  const FunctionSpace& fs = in.fs_to();
  const int nlayers = fs.nlayers(), ndf1 = in.fs_to().ndf(), ndf2 = in.fs_from().ndf();
  psy::for_each_cell(
      "transpose_matrix", fs.mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        for (int k = 0; k < nlayers; ++k) {
          const int ik = cell * nlayers + k;
          for (int df1 = 0; df1 < ndf1; ++df1)
            for (int df2 = 0; df2 < ndf2; ++df2) m_out(ik, df2, df1) = m_in(ik, df1, df2);
        }
      });
}

// Zeroes the operator's rows for dofs on the bottom and top of the domain.
template <class Real>
void enforce_operator_bc(const OperatorT<Real>& op) {
  const auto m = op.matrix();
  const FunctionSpace& fs = op.fs_to();
  const auto bv = boundary_values(fs);
  const int nlayers = fs.nlayers(), ndf1 = fs.ndf(), ndf2 = op.fs_from().ndf();
  psy::for_each_cell(
      "enforce_operator_bc", fs.mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        for (int side = 0; side < 2; ++side) {
          const int ik = cell * nlayers + (side == 0 ? 0 : nlayers - 1);
          for (int df = 0; df < ndf1; ++df)
            for (int df2 = 0; df2 < ndf2; ++df2) m(ik, df, df2) = m(ik, df, df2) * static_cast<Real>(bv(df, side));
        }
      });
}

// cma = the cell-local operator assembled column by column.
inline void columnwise_op_asm(const SolverOperator& op, const ColumnwiseOperator& cma) {
  const kernels::ConstSolverMatrix local = op.matrix();
  const ColumnwiseView c = cma.view();
  const auto banded_to = cma.column_banded_dofmap_to(), banded_from = cma.column_banded_dofmap_from();
  const FunctionSpace& fs = op.fs_to();
  const int nlayers = fs.nlayers(), ndf_to = fs.ndf(), ndf_from = op.fs_from().ndf();
  psy::for_each_cell(
      "columnwise_op_asm", fs.mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        kernels::columnwise_op_asm_kernel_code(cell, nlayers, local, c, ndf_to, banded_to, ndf_from, banded_from);
      });
}

inline void columnwise_op_asm_m2v_lumped_inv(const SolverOperator& mm_w2v, const ColumnwiseOperator& cma) {
  const kernels::ConstSolverMatrix local = mm_w2v.matrix();
  const ColumnwiseView c = cma.view();
  const auto banded = cma.column_banded_dofmap_to();
  const FunctionSpace& fs = mm_w2v.fs_to();
  const int nlayers = fs.nlayers(), ndf = fs.ndf();
  psy::for_each_cell(
      "columnwise_op_asm_m2v_lumped_inv", fs.mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        kernels::columnwise_op_asm_m2v_lumped_inv_krnl_code(cell, nlayers, local, c, ndf, banded);
      });
}

inline void columnwise_op_asm_diag_hmht(const SolverOperator& div_h, const SolverOperator& mm_w2h,
                                        const ColumnwiseOperator& cma) {
  const kernels::ConstSolverMatrix dh = div_h.matrix(), m2h = mm_w2h.matrix();
  const ColumnwiseView c = cma.view();
  const auto banded = cma.column_banded_dofmap_to();
  const FunctionSpace& w3 = div_h.fs_to();
  const int nlayers = w3.nlayers(), ndf_w3 = w3.ndf(), ndf_w2h = div_h.fs_from().ndf();
  psy::for_each_cell(
      "columnwise_op_asm_diag_hmht", w3.mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        kernels::columnwise_op_asm_diag_hmht_kernel_code(cell, nlayers, dh, m2h, c, ndf_w3, banded, ndf_w2h);
      });
}

// c += a b, column by column.
inline void columnwise_op_mul(const ColumnwiseOperator& a, const ColumnwiseOperator& b, const ColumnwiseOperator& c) {
  const ColumnwiseView va = a.view(), vb = b.view(), vc = c.view();
  psy::for_each_cell(
      "columnwise_op_mul", c.fs_to().mesh().last_halo_cell(1),
      KOKKOS_LAMBDA(const int cell) { kernels::columnwise_op_mul_kernel_code(cell, va, vb, vc); });
}

// c = alpha a + beta b, column by column.
inline void columnwise_op_scaledadd(const ColumnwiseOperator& a, const ColumnwiseOperator& b,
                                    const ColumnwiseOperator& c, const r_solver alpha, const r_solver beta) {
  const ColumnwiseView va = a.view(), vb = b.view(), vc = c.view();
  psy::for_each_cell(
      "columnwise_op_scaledadd", c.fs_to().mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        kernels::columnwise_op_scaledadd_kernel_code(cell, va, vb, vc, alpha, beta);
      });
}

// Work space for columnwise_op_appinv, kept between calls.
struct ColumnwiseSolveWork {
  Kokkos::View<r_solver**> c_prime, d_prime;  // (cell, row)
};

// lhs = a^-1 x for a tridiagonal a (three stored bands).
inline void columnwise_op_appinv(const SolverField& lhs, const SolverField& x, const ColumnwiseOperator& a,
                                 ColumnwiseSolveWork& work) {
  const ColumnwiseView va = a.view();
  if (va.bandwidth != 3) throw std::runtime_error("columnwise_op_appinv: the operator must be tridiagonal");
  exchange_if_dirty(x);
  const auto ld = lhs.data();
  const Kokkos::View<const r_solver*> xd = x.data();
  const kernels::Dofmap map = lhs.fs().dofmap();
  const auto indirection = a.indirection_dofmap_to();
  const int ncell = lhs.fs().mesh().last_halo_cell(1);
  if (static_cast<int>(work.c_prime.extent(0)) != ncell || static_cast<int>(work.c_prime.extent(1)) != va.nrow) {
    work.c_prime = Kokkos::View<r_solver**>("c_prime", ncell, va.nrow);
    work.d_prime = Kokkos::View<r_solver**>("d_prime", ncell, va.nrow);
  }
  const auto c_prime = work.c_prime, d_prime = work.d_prime;
  psy::for_each_cell(
      "columnwise_op_appinv", ncell, KOKKOS_LAMBDA(const int cell) {
        kernels::columnwise_op_appinv_kernel_code(cell, ld, xd, va, map, indirection, c_prime, d_prime);
      });
  lhs.set_dirty();
}

}  // namespace lfric::ops
