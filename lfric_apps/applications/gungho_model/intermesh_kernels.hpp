// Inter-grid kernels of the multi-resolution coupling (intermesh_mappings_alg_mod): the conservative restriction of a
// density (sci_restrict_scalar_weighted_kernel_mod) with its weights (sci_weights_intermesh_w3_kernel_mod), and the masked
// linear prolongation of one data value of a multidata field (sci_prolong_multidata_linear_kernel_mod). The unweighted
// restriction and injection are components/science/intergrid_kernels.hpp's, the unmasked linear prolongation nudging_kernels.hpp's.
#pragma once

#include "components/science/intergrid_kernels.hpp"
#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"

namespace gungho_model::intermesh_kernels {

using lfric::r_def;
namespace psy = lfric::psy;
using psy::ANY_DISCONTINUOUS_SPACE;
using psy::CELL_COLUMN;
using psy::GH_COARSE;
using psy::GH_FINE;
using psy::GH_READ;
using psy::GH_REAL;
using psy::GH_WRITE;
using psy::STENCIL;

// weights_intermesh_w3_kernel: on each fine cell, the coarse cell's volume (mass matrix diagonal) over the number of fine cells
// under it and over the fine cell's volume.
struct weights_intermesh_w3_kernel {
  static constexpr const char* name = "weights_intermesh_w3";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1), GH_FINE),    // weights_fine
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1), GH_FINE),     // mm_w3_fine
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2), GH_COARSE));  // mm_w3_coarse
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::CellMap& cell_map, const psy::inout_fine<>& weights_fine,
                               const psy::in_fine<>& mm_w3_fine, const psy::in<>& mm_w3_coarse) const {
    const r_def denom = static_cast<r_def>(cell_map.ncpc_x() * cell_map.ncpc_y());
    for (int y = 0; y < cell_map.ncpc_y(); ++y)
      for (int x = 0; x < cell_map.ncpc_x(); ++x) {
        const int cell = cell_map(x, y);
        for (int k = 0; k < col.nlayers; ++k) weights_fine(cell, 0, k) = mm_w3_coarse(0, k) / denom / mm_w3_fine(cell, 0, k);
      }
  }
};

// restrict_scalar_weighted_kernel: the coarse value is the sum over the fine cells under it of value * (1/n) / weight.
struct restrict_scalar_weighted_kernel {
  static constexpr const char* name = "restrict_scalar_weighted";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1), GH_COARSE),  // coarse_field
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2), GH_FINE),     // fine_field
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2), GH_FINE));    // weights
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr std::size_t column_scratch_bytes(const int levels) {
    return lfric::column_array_bytes<r_def>(levels);
  }
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::CellMap& cell_map, const psy::out<>& coarse,
                               const psy::in_fine<>& fine, const psy::in_fine<>& weights) const {
    const r_def denom = 1.0 / static_cast<r_def>(cell_map.ncpc_x() * cell_map.ncpc_y());
    const int top_df = col.nlayers - 2 + fine.ndf();
    LFRIC_COLUMN_SCRATCH(col);
    LFRIC_COLUMN_ARRAY(r_def, coarse_value, column_levels);
    for (int k = 0; k <= top_df; ++k) coarse_value[k] = 0.0;
    for (int y = 0; y < cell_map.ncpc_y(); ++y)
      for (int x = 0; x < cell_map.ncpc_x(); ++x) {
        const int cell = cell_map(x, y);
        for (int k = 0; k <= top_df; ++k)
          coarse_value[k] = coarse_value[k] + fine(cell, 0, k) * denom / weights(cell, 0, k);
      }
    for (int k = 0; k <= top_df; ++k) coarse(0, k) = coarse_value[k];
  }
};

// prolong_multidata_linear_kernel for one of the field's ndata values (the caller loops over them; they are independent): the linear
// reconstruction of prolong_scalar_linear_kernel where the coarse cell and its four CROSS neighbours exist and are all inside
// the mask (a W3 field of the 2D mesh, above zero), else the coarse value. The Fortran's central row test (2*y_idx == ncpc_y) is as written.
struct prolong_multidata_linear_kernel {
  static constexpr const char* name = "prolong_multidata_linear";
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1), GH_FINE),                          // fine_field
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2), STENCIL(psy::CROSS), GH_COARSE),    // coarse_field
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3), STENCIL(psy::CROSS), GH_COARSE));   // coarse_mask
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::CellMap& cell_map, const psy::inout_fine<>& fine,
                               const psy::in_stencil<>& coarse, const psy::in_stencil<>& mask) const {
    const int nx_i = cell_map.ncpc_x(), ny_i = cell_map.ncpc_y();
    const r_def nx = static_cast<r_def>(nx_i), ny = static_cast<r_def>(ny_i);
    const int top_df = col.nlayers - 2 + coarse.ndf();
    bool full = coarse.size() == 5;
    if (full)
      for (int m = 0; m < 5; ++m) full = full && mask(m, 0, 0) > 0.0;
    for (int y_idx = 1; y_idx <= ny_i; ++y_idx)
      for (int x_idx = 1; x_idx <= nx_i; ++x_idx) {
        const int cell = cell_map(x_idx - 1, y_idx - 1);
        for (int k = 0; k <= top_df; ++k) {
          const r_def coeff_c = coarse(0, 0, k);
          if (!full) {
            fine(cell, 0, k) = coeff_c;
            continue;
          }
          const r_def x_fine = static_cast<r_def>(x_idx) - 0.5 - 0.5 * nx;
          const r_def y_fine = static_cast<r_def>(y_idx) - 0.5 - 0.5 * ny;
          r_def coeff_a, coeff_b;
          if (2 * x_idx < nx_i + 1) {
            coeff_a = -(coarse(1, 0, k) - coeff_c) / nx;
          } else if (2 * x_idx == nx_i + 1) {
            coeff_a = 0.0;
          } else {
            coeff_a = (coarse(3, 0, k) - coeff_c) / nx;
          }
          if (2 * y_idx < ny_i + 1) {
            coeff_b = -(coarse(4, 0, k) - coeff_c) / ny;
          } else if (2 * y_idx == ny_i) {
            coeff_b = 0.0;
          } else {
            coeff_b = (coarse(2, 0, k) - coeff_c) / ny;
          }
          fine(cell, 0, k) = coeff_a * x_fine + coeff_b * y_fine + coeff_c;
        }
      }
  }
};

}  // namespace gungho_model::intermesh_kernels
