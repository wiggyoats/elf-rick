// Shared by the transport (W3 at W2 nodes), the solver operators and the physics mappings.
#pragma once

#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"

namespace gungho_model::sci_k {

using lfric::r_def;
namespace psy = lfric::psy;
using psy::ANY_SPACE;
using psy::CELL_COLUMN;
using psy::GH_BASIS;
using psy::GH_EVALUATOR;
using psy::GH_INC;
using psy::GH_READ;
using psy::GH_REAL;
using psy::GH_WRITE;
using psy::W3;
using psy::Wtheta;
using psy::field;

// sample_field_kernel (lfric_core inter_function_space/sample_field_kernel_mod): adds a field, evaluated at each node
// of another space and weighted by the node's reciprocal multiplicity, to the first field. Used for W3 fields at
// Wtheta nodes (the solver, Real = r_solver) and at W2 nodes (the transport, Real = r_def).
template <class Real = r_def>
struct sample_field_kernel {
  static constexpr const char* name = "sample_field";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, ANY_SPACE(1)),    // field_1
                                              field(GH_REAL, GH_READ, ANY_SPACE(1)),   // rmultiplicity
                                              field(GH_REAL, GH_READ, ANY_SPACE(2)));  // field_2
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(2), GH_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<Real>& f1,
                               const psy::in<Real>& rmultiplicity, const psy::in<Real>& f2,
                               const psy::Basis& basis_2) const {
    for (int k = 0; k < col.nlayers; ++k)
      for (int df = 0; df < f1.ndf(); ++df) {
        Real f_at_node = 0;
        for (int d2 = 0; d2 < f2.ndf(); ++d2) f_at_node = f_at_node + f2(d2, k) * static_cast<Real>(basis_2(0, d2, df));
        f1(df, k) = f1(df, k) + f_at_node * rmultiplicity(df, k);
      }
  }
};

}  // namespace gungho_model::sci_k
