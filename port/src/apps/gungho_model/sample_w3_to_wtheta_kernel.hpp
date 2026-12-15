// Shared by the physics mappings and the solver operators.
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

// sample_w3_to_wtheta_kernel (lfric_core inter_function_space/sci_sample_w3_to_wtheta_kernel_mod; Real = the field's
// precision: r_def in the physics, r_solver in the solver): a W3 field at the Wtheta
// nodes by linear interpolation in height, in log space at the top when both
// values are positive. The weights are differences of the (r_def) heights
// rounded to the field's precision.
template <class Real = r_def>
struct sample_w3_to_wtheta_kernel {
  static constexpr const char* name = "sample_w3_to_wtheta";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, Wtheta),   // field_wt
                                              field(GH_REAL, GH_READ, W3),        // field_w3
                                              field(GH_REAL, GH_READ, Wtheta),    // height_wt
                                              field(GH_REAL, GH_READ, W3));       // height_w3
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<Real>& field_wt,
                               const psy::in<Real>& field_w3, const psy::in<>& height_wt,
                               const psy::in<>& height_w3) const {
    Real denom = static_cast<Real>(height_w3(0, 1) - height_w3(0, 0));
    Real upper = static_cast<Real>(height_wt(0, 0) - height_w3(0, 0));
    Real lower = static_cast<Real>(height_w3(0, 1) - height_wt(0, 0));
    field_wt(0, 0) = upper / denom * field_w3(0, 1) + lower / denom * field_w3(0, 0);
    for (int k = 1; k < col.nlayers; ++k) {
      denom = static_cast<Real>(height_w3(0, k) - height_w3(0, k - 1));
      upper = static_cast<Real>(height_wt(0, k) - height_w3(0, k - 1));
      lower = static_cast<Real>(height_w3(0, k) - height_wt(0, k));
      field_wt(0, k) = upper / denom * field_w3(0, k) + lower / denom * field_w3(0, k - 1);
    }
    const int k = col.nlayers;
    denom = static_cast<Real>(height_w3(0, k - 1) - height_w3(0, k - 2));
    upper = static_cast<Real>(height_wt(0, k) - height_w3(0, k - 2));
    lower = static_cast<Real>(height_w3(0, k - 1) - height_wt(0, k));
    Real top;
    if (field_w3(0, k - 1) > Real(0) && field_w3(0, k - 2) > Real(0)) {
      const Real log_top = upper / denom * psy::log(field_w3(0, k - 1)) +
                           lower / denom * psy::log(field_w3(0, k - 2));
      top = psy::exp(log_top);
    } else {
      top = upper / denom * field_w3(0, k - 1) + lower / denom * field_w3(0, k - 2);
    }
    field_wt(0, k) = top;
  }
};

}  // namespace gungho_model::sci_k
