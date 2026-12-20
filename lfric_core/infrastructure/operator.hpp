// A locally assembled operator: one small dense matrix per cell, mapping the
// dofs of one function space on that cell to those of another. Stands in for
// LFRic's operator types ("LMA" operators), one per precision.
#pragma once

#include <Kokkos_Core.hpp>

#include <memory>
#include <string>

#include "infrastructure/constants.hpp"
#include "infrastructure/function_space.hpp"

namespace lfric {

template <class Real>
class OperatorT {
 public:
  using value_type = Real;
  // matrix(cell * nlayers + layer, df_to, df_from)
  using Matrix = lfric::View<Real***>;

  OperatorT() = default;
  OperatorT(std::shared_ptr<const FunctionSpace> fs_to, std::shared_ptr<const FunctionSpace> fs_from,
            const std::string& name = "operator")
      : fs_to_(std::move(fs_to)),
        fs_from_(std::move(fs_from)),
        matrix_(name, static_cast<std::size_t>(fs_to_->mesh().ncells_2d()) * fs_to_->nlayers(), fs_to_->ndf(),
                fs_from_->ndf()) {}

  bool is_initialised() const { return static_cast<bool>(fs_to_); }
  const FunctionSpace& fs_to() const { return *fs_to_; }
  const FunctionSpace& fs_from() const { return *fs_from_; }
  std::shared_ptr<const FunctionSpace> fs_to_ptr() const { return fs_to_; }
  std::shared_ptr<const FunctionSpace> fs_from_ptr() const { return fs_from_; }
  const Matrix& matrix() const { return matrix_; }

  // A separate copy of the values in precision `To`: LFRic's
  // operator_setval_x kernel, which also converts between precisions.
  template <class To = Real>
  OperatorT<To> copy_as(const std::string& name = "operator") const {
    OperatorT<To> out(fs_to_, fs_from_, name);
    const auto dst = out.matrix();
    const lfric::View<const Real***> src = matrix_;
    const int n1 = static_cast<int>(src.extent(1)), n2 = static_cast<int>(src.extent(2));
    Kokkos::parallel_for(
        "operator_setval_x", Kokkos::RangePolicy<>(0, static_cast<int>(src.extent(0))), KOKKOS_LAMBDA(const int ik) {
          for (int i = 0; i < n1; ++i)
            for (int j = 0; j < n2; ++j) dst(ik, i, j) = static_cast<To>(src(ik, i, j));
        });
    Kokkos::fence();  // host code reads the managed memory next
    return out;
  }
  OperatorT deep_copy(const std::string& name = "operator") const { return copy_as<Real>(name); }

 private:
  std::shared_ptr<const FunctionSpace> fs_to_, fs_from_;
  Matrix matrix_;
};

using Operator = OperatorT<r_def>;           // LFRic operator_type
using SolverOperator = OperatorT<r_solver>;  // LFRic r_solver_operator_type

}  // namespace lfric
