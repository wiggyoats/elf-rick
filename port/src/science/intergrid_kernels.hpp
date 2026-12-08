// Kernels that move fields between the meshes of a multigrid hierarchy: ports of LFRic's inter-grid kernels
// sci_restrict_scalar_unweighted / _masked and sci_prolong_scalar_unweighted / _masked, as functors with the
// Fortran's metadata, run by psy::invoke from the ops:: functions of science/intergrid.hpp. Each is called for one
// cell of the coarse mesh with the map of the fine cells under it; the fine field is the whole field, addressed
// by those cells (psy::in_fine).
#pragma once

#include "infrastructure/kernel.hpp"

namespace lfric::kernels {

inline constexpr int max_restrict_layers = 512;

// Each coarse value is the mean of the fine values in the cells it covers. As in the Fortran, each fine value is
// multiplied by 1/n before it is added.
template <class Real>
struct restrict_scalar_unweighted_kernel {
  static constexpr const char* name = "restrict_scalar_unweighted";
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_WRITE, psy::ANY_DISCONTINUOUS_SPACE(1), psy::GH_COARSE),  // coarse
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(2), psy::GH_FINE));    // fine
  static constexpr auto operates_on = psy::CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::CellMap& cell_map, const psy::out<Real>& coarse,
                               const psy::in_fine<Real>& fine) const {
    const int ndf = fine.ndf();
    const Real denom = Real(1) / static_cast<Real>(cell_map.ncpc_x() * cell_map.ncpc_y());
    const int top_df = col.nlayers - 2 + ndf;
    Real coarse_value[max_restrict_layers];
    for (int k = 0; k <= top_df; ++k) coarse_value[k] = 0;
    for (int y = 0; y < cell_map.ncpc_y(); ++y)
      for (int x = 0; x < cell_map.ncpc_x(); ++x)
        for (int k = 0; k <= top_df; ++k) {
          const Real share = fine(cell_map(x, y), 0, k) * denom;
          coarse_value[k] = coarse_value[k] + share;
        }
    for (int k = 0; k <= top_df; ++k) coarse(0, k) = coarse_value[k];
  }
};

// Add each coarse value to every fine cell it covers.
template <class Real>
struct prolong_scalar_unweighted_kernel {
  static constexpr const char* name = "prolong_scalar_unweighted";
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_READWRITE, psy::ANY_DISCONTINUOUS_SPACE(1), psy::GH_FINE),  // fine
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(2), psy::GH_COARSE));    // coarse
  static constexpr auto operates_on = psy::CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::CellMap& cell_map, const psy::inout_fine<Real>& fine,
                               const psy::in<Real>& coarse) const {
    const int top_df = col.nlayers - 2 + fine.ndf();
    for (int y = 0; y < cell_map.ncpc_y(); ++y)
      for (int x = 0; x < cell_map.ncpc_x(); ++x)
        for (int k = 0; k <= top_df; ++k) fine(cell_map(x, y), 0, k) = fine(cell_map(x, y), 0, k) + coarse(0, k);
  }
};

// The mean over the covered fine cells whose mask is set (a limited-area model's solver mask).
template <class Real>
struct restrict_scalar_masked_kernel {
  static constexpr const char* name = "restrict_scalar_masked";
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_WRITE, psy::ANY_DISCONTINUOUS_SPACE(1), psy::GH_COARSE),  // coarse
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(2), psy::GH_FINE),     // fine
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(2), psy::GH_FINE));    // mask_fine
  static constexpr auto operates_on = psy::CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::CellMap& cell_map, const psy::out<Real>& coarse,
                               const psy::in_fine<Real>& fine, const psy::in_fine<Real>& mask_fine) const {
    const int ndf = fine.ndf();
    Real non_zero_cells = 0;
    for (int y = 0; y < cell_map.ncpc_y(); ++y)
      for (int x = 0; x < cell_map.ncpc_x(); ++x)
        non_zero_cells = non_zero_cells + mask_fine(cell_map(x, y), ndf - 1, 0);
    const Real denom = non_zero_cells > Real(0.5) ? Real(1) / non_zero_cells : Real(1);
    const int top_df = col.nlayers - 2 + ndf;
    Real coarse_value[max_restrict_layers];
    for (int k = 0; k <= top_df; ++k) coarse_value[k] = 0;
    for (int y = 0; y < cell_map.ncpc_y(); ++y)
      for (int x = 0; x < cell_map.ncpc_x(); ++x)
        for (int k = 0; k <= top_df; ++k)
          coarse_value[k] = coarse_value[k] + mask_fine(cell_map(x, y), 0, 0) * fine(cell_map(x, y), 0, k) * denom;
    for (int k = 0; k <= top_df; ++k) coarse(0, k) = coarse_value[k];
  }
};

// Add the masked coarse value to every fine cell it covers.
template <class Real>
struct prolong_scalar_masked_kernel {
  static constexpr const char* name = "prolong_scalar_masked";
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_READWRITE, psy::ANY_DISCONTINUOUS_SPACE(1), psy::GH_FINE),  // fine
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(2), psy::GH_COARSE),     // coarse
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(1), psy::GH_FINE));      // mask_fine
  static constexpr auto operates_on = psy::CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::CellMap& cell_map, const psy::inout_fine<Real>& fine,
                               const psy::in<Real>& coarse, const psy::in_fine<Real>& mask_fine) const {
    const int top_df = col.nlayers - 2 + fine.ndf();
    for (int y = 0; y < cell_map.ncpc_y(); ++y)
      for (int x = 0; x < cell_map.ncpc_x(); ++x)
        for (int k = 0; k <= top_df; ++k)
          fine(cell_map(x, y), 0, k) = fine(cell_map(x, y), 0, k) + mask_fine(cell_map(x, y), 0, 0) * coarse(0, k);
  }
};

}  // namespace lfric::kernels
