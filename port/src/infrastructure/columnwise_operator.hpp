// A column-assembled operator: for each vertical column of cells, one banded
// matrix coupling the dofs of that column in one function space to those in
// another. Port of LFRic's columnwise_operator_type ("CMA" operators), which
// exist only in solver precision.
//
// Both spaces must be horizontally discontinuous (W3, Wtheta, W2V), so that
// columns do not share dofs.
//
// Row i of the matrix (one-based, as in LFRic) has entries in columns
// ceil((alpha i - gamma_p) / beta) to floor((alpha i + gamma_m) / beta). The
// band is stored as matrix(cell, i - 1, j - j_minus(i)).
#pragma once

#include <Kokkos_Core.hpp>

#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>

#include "infrastructure/constants.hpp"
#include "infrastructure/function_space.hpp"

namespace lfric {

// The part of a columnwise operator that kernels need; cheap to copy into a
// parallel loop.
struct ColumnwiseView {
  Kokkos::View<r_solver***> matrix;  // (cell, row, band)
  int alpha = 0, beta = 0, gamma_m = 0, gamma_p = 0;
  int bandwidth = 0, nrow = 0, ncol = 0;

  // First and last (one-based) column with a stored entry in one-based row
  // i. LFRic computes these in solver precision; so does this.
  KOKKOS_INLINE_FUNCTION int j_minus(const int i) const {
    return static_cast<int>(Kokkos::ceil(static_cast<r_solver>(alpha * i - gamma_p) / (r_solver(1) * beta)));
  }
  KOKKOS_INLINE_FUNCTION int j_plus(const int i) const {
    return static_cast<int>(Kokkos::floor(static_cast<r_solver>(alpha * i + gamma_m) / (r_solver(1) * beta)));
  }
};

class ColumnwiseOperator {
 public:
  using value_type = r_solver;
  ColumnwiseOperator() = default;

  // The band wide enough to hold an assembled cell-local operator.
  ColumnwiseOperator(std::shared_ptr<const FunctionSpace> fs_to, std::shared_ptr<const FunctionSpace> fs_from,
                     const std::string& name = "columnwise_operator")
      : fs_to_(std::move(fs_to)), fs_from_(std::move(fs_from)) {
    extract_mesh_fs_info();
    view_.alpha = ndof_interior_from_ + ndof_face_from_;
    view_.beta = ndof_interior_to_ + ndof_face_to_;
    view_.gamma_m = (fs_from_->ndf() - 1) * (ndof_interior_to_ + ndof_face_to_);
    view_.gamma_p = (fs_to_->ndf() - 1) * (ndof_interior_from_ + ndof_face_from_);
    finish(name);
  }

  // A band given explicitly.
  ColumnwiseOperator(std::shared_ptr<const FunctionSpace> fs_to, std::shared_ptr<const FunctionSpace> fs_from,
                     const int alpha, const int beta, const int gamma_m, const int gamma_p,
                     const std::string& name = "columnwise_operator")
      : fs_to_(std::move(fs_to)), fs_from_(std::move(fs_from)) {
    extract_mesh_fs_info();
    view_.alpha = alpha;
    view_.beta = beta;
    view_.gamma_m = gamma_m;
    view_.gamma_p = gamma_p;
    finish(name);
  }

  // An empty operator with the band of the product (this)(b).
  ColumnwiseOperator product(const ColumnwiseOperator& b, const std::string& name = "columnwise_product") const {
    if (fs_from_ != b.fs_to_) throw std::runtime_error("columnwise product: function spaces do not match");
    const ColumnwiseView &va = view_, &vb = b.view_;
    return ColumnwiseOperator(fs_to_, b.fs_from_, va.alpha * vb.alpha, va.beta * vb.beta,
                              vb.alpha * va.gamma_m + va.beta * vb.gamma_m,
                              vb.alpha * va.gamma_p + va.beta * vb.gamma_p, name);
  }

  // An empty operator with the band of the sum (this) + (b).
  ColumnwiseOperator sum(const ColumnwiseOperator& b, const std::string& name = "columnwise_sum") const {
    if (fs_to_ != b.fs_to_ || fs_from_ != b.fs_from_)
      throw std::runtime_error("columnwise sum: function spaces do not match");
    const ColumnwiseView &va = view_, &vb = b.view_;
    if (va.alpha != vb.alpha || va.beta != vb.beta) throw std::runtime_error("columnwise sum: bands do not match");
    return ColumnwiseOperator(fs_to_, fs_from_, va.alpha, va.beta, va.gamma_m > vb.gamma_m ? va.gamma_m : vb.gamma_m,
                              va.gamma_p > vb.gamma_p ? va.gamma_p : vb.gamma_p, name);
  }

  bool is_initialised() const { return static_cast<bool>(fs_to_); }
  const FunctionSpace& fs_to() const { return *fs_to_; }
  const FunctionSpace& fs_from() const { return *fs_from_; }
  const ColumnwiseView& view() const { return view_; }

  // (df, layer): the one-based row (or column) of the banded matrix for a
  // cell's dof on a layer.
  const Kokkos::View<const int**>& column_banded_dofmap_to() const { return banded_to_; }
  const Kokkos::View<const int**>& column_banded_dofmap_from() const { return banded_from_; }
  // (row - 1): where that row's value sits in a field, as a one-based offset
  // from the column's first dof.
  const Kokkos::View<const int*>& indirection_dofmap_to() const { return indirection_to_; }
  const Kokkos::View<const int*>& indirection_dofmap_from() const { return indirection_from_; }

 private:
  void extract_mesh_fs_info() {
    ndof_face_to_ = fs_to_->ndof_face_v();
    ndof_face_from_ = fs_from_->ndof_face_v();
    ndof_interior_to_ = fs_to_->ndof_interior();
    ndof_interior_from_ = fs_from_->ndof_interior();
    if (ndof_interior_to_ + 2 * ndof_face_to_ != fs_to_->ndf() ||
        ndof_interior_from_ + 2 * ndof_face_from_ != fs_from_->ndf())
      throw std::runtime_error("columnwise operator: function spaces must be horizontally discontinuous");
    const int nlayers = fs_to_->nlayers();
    view_.nrow = nlayers * ndof_interior_to_ + (nlayers + 1) * ndof_face_to_;
    view_.ncol = nlayers * ndof_interior_from_ + (nlayers + 1) * ndof_face_from_;
  }

  static int gcd(int a, int b) {
    int large = a < 0 ? -a : a, small = b < 0 ? -b : b;
    if (large < small) std::swap(large, small);
    if (large == 0) return 1;
    while (small > 0) {
      const int t = small;
      small = large % small;
      large = t;
    }
    return large;
  }

  void finish(const std::string& name) {
    const int g = gcd(view_.alpha, view_.beta);
    if (g > 1) {
      view_.alpha /= g;
      view_.beta /= g;
      view_.gamma_m /= g;
      view_.gamma_p /= g;
    }
    view_.bandwidth = 1 + static_cast<int>(std::ceil(static_cast<r_solver>(view_.gamma_m + view_.gamma_p) /
                                                     static_cast<r_solver>(view_.beta)));
    view_.matrix = Kokkos::View<r_solver***>(name, fs_from_->mesh().ncells_2d(), view_.nrow, view_.bandwidth);
    build_dofmap(*fs_to_, ndof_interior_to_ + ndof_face_to_, view_.nrow, banded_to_, indirection_to_);
    build_dofmap(*fs_from_, ndof_interior_from_ + ndof_face_from_, view_.ncol, banded_from_, indirection_from_);
  }

  // Port of build_dofmaps for one of the two spaces.
  static void build_dofmap(const FunctionSpace& fs, const int dofs_per_layer, const int nrow,
                           Kokkos::View<const int**>& banded_out, Kokkos::View<const int*>& indirection_out) {
    const int nlayers = fs.nlayers(), ndf = fs.ndf();
    Kokkos::View<int**> banded("column_banded_dofmap", ndf, nlayers);
    Kokkos::View<int*> indirection("indirection_dofmap", nrow);
    const auto banded_h = Kokkos::create_mirror_view(banded);
    const auto indirection_h = Kokkos::create_mirror_view(indirection);
    for (int df = 1; df < ndf; ++df)
      if (fs.dofmap_host(0, df) < fs.dofmap_host(0, 0))
        throw std::runtime_error("columnwise operator: first entry in dofmap is not the smallest");
    for (int k = 0; k < nlayers; ++k)
      for (int df = 0; df < ndf; ++df) {
        const int column_dof = (fs.dofmap_host(0, df) - fs.dofmap_host(0, 0) + 1) + k;
        banded_h(df, k) = k * dofs_per_layer + df + 1;
        indirection_h(banded_h(df, k) - 1) = column_dof;
      }
    Kokkos::deep_copy(banded, banded_h);
    Kokkos::deep_copy(indirection, indirection_h);
    banded_out = banded;
    indirection_out = indirection;
  }

  std::shared_ptr<const FunctionSpace> fs_to_, fs_from_;
  ColumnwiseView view_;
  int ndof_face_to_ = 0, ndof_face_from_ = 0, ndof_interior_to_ = 0, ndof_interior_from_ = 0;
  Kokkos::View<const int**> banded_to_, banded_from_;
  Kokkos::View<const int*> indirection_to_, indirection_from_;
};

}  // namespace lfric
