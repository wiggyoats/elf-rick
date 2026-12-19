// Kernels of the nudging towards a reference file (see nudging.cpp): ports of newtonian_nudging_kernel_mod and
// convolution_2d_kernel_mod. Their PSy layer is hand-written (psykal_lite_mod: invoke_newtonian_nudging_kernel_type and
// invoke_convolution_2d_kernel_type): a loop over the owned cells, the stencil field exchanged to the stencil's depth
// if dirty, and the increment set dirty. That is what psy::invoke derives from the metadata.
#pragma once

#include <algorithm>

#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"

namespace gungho_model::nudging_kernels {

using lfric::r_def;
namespace psy = lfric::psy;
using psy::ANY_DISCONTINUOUS_SPACE;
using psy::CELL_COLUMN;
using psy::GH_INTEGER;
using psy::GH_READ;
using psy::GH_REAL;
using psy::GH_WRITE;
using psy::REGION;
using psy::STENCIL;
using psy::field;
using psy::scalar;
using psy::scalar_array;

// The levels of a column the nudging touches (the two kernels share these lines): from min_level to max_level, no higher
// than the tropopause (less 1 for W3, whose levels lie between the Wtheta ones) and the top of the column.
KOKKOS_INLINE_FUNCTION int min_level_loc(const int min_level) { return std::max(min_level, 0); }
KOKKOS_INLINE_FUNCTION int max_level_loc(const int nlayers, const int ndf_3d, const int max_level, const int tropopause) {
  const int nl = nlayers - 2 + ndf_3d;  // nlayers for Wtheta, nlayers - 1 for W3
  return std::max(std::min(std::min(max_level, tropopause - 2 + ndf_3d), nl), 0);
}

// newtonian_nudging_kernel: the increment towards the reference field, level by level, weighted in time and the vertical.
struct newtonian_nudging_kernel {
  static constexpr const char* name = "newtonian_nudging";
  static constexpr auto meta_args = psy::args(
      field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),     // increment
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1)),      // field_in
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1)),      // field_ref
      scalar_array(GH_REAL, GH_READ),                           // vert_weights
      field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),   // tropopause_level
      scalar(GH_INTEGER, GH_READ),                              // min_level
      scalar(GH_INTEGER, GH_READ),                              // max_level
      scalar(GH_REAL, GH_READ));                                // time_weight
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& increment, const psy::in<>& field_in,
                               const psy::in<>& field_ref, const psy::ScalarArray<r_def>& vert_weights,
                               const psy::in<int>& tropopause_level, const int min_level, const int max_level,
                               const r_def time_weight) const {
    const int lo = min_level_loc(min_level);
    const int hi = max_level_loc(col.nlayers, increment.ndf(), max_level, tropopause_level(0, 0));
    // vert_weights start from 1 in the Fortran (whether W3 or Wtheta): index k here
    for (int k = lo; k <= hi; ++k) increment(0, k) = (field_ref(0, k) - field_in(0, k)) * time_weight * vert_weights(k);
  }
};

// convolution_2d_kernel: the weighted sum of the difference field over the cell's REGION stencil (weights: a multidata
// field of the stencil's size, one value per stencil cell), then the time and vertical weights. It updates what the
// algorithm has set to zero.
struct convolution_2d_kernel {
  static constexpr const char* name = "convolution_2d";
  static constexpr auto meta_args = psy::args(
      field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),                   // filtered_field
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1), STENCIL(REGION)),   // field_in
      scalar_array(GH_REAL, GH_READ),                                         // vert_weights
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(9)),                    // conv_weights (multidata)
      field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),                 // tropopause_level
      scalar(GH_INTEGER, GH_READ),                                            // min_level
      scalar(GH_INTEGER, GH_READ),                                            // max_level
      scalar(GH_REAL, GH_READ));                                              // time_weight
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& filtered_field,
                               const psy::in_stencil<>& field_in, const psy::ScalarArray<r_def>& vert_weights,
                               const psy::in<>& conv_weights, const psy::in<int>& tropopause_level, const int min_level,
                               const int max_level, const r_def time_weight) const {
    const int lo = min_level_loc(min_level);
    const int hi = max_level_loc(col.nlayers, filtered_field.ndf(), max_level, tropopause_level(0, 0));
    for (int i = 0; i < field_in.size(); ++i)
      for (int k = lo; k <= hi; ++k) filtered_field(0, k) = filtered_field(0, k) + field_in(i, 0, k) * conv_weights(0, i);
    for (int k = lo; k <= hi; ++k) filtered_field(0, k) = filtered_field(0, k) * time_weight * vert_weights(k);
  }
};

}  // namespace gungho_model::nudging_kernels
