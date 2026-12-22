// Kernels that move fields between the meshes of a multigrid hierarchy: ports of LFRic's inter-grid kernels
// sci_restrict_scalar_unweighted / _masked and sci_prolong_scalar_unweighted / _masked, as functors with the
// Fortran's metadata, run by psy::invoke from the ops:: functions of components/science/intergrid.hpp. Each is called for one
// cell of the coarse mesh with the map of the fine cells under it; the fine field is the whole field, addressed
// by those cells (psy::in_fine).
#pragma once

#include "infrastructure/kernel.hpp"

namespace lfric::kernels {

inline constexpr int max_restrict_layers = lfric::max_column_layers;

// Each coarse value is the mean of the fine values in the cells it covers. As in the Fortran, each fine value is
// multiplied by 1/n before it is added.
template <class Real>
struct restrict_scalar_unweighted_kernel {
  static constexpr const char* name = "restrict_scalar_unweighted";
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_WRITE, psy::ANY_DISCONTINUOUS_SPACE(1), psy::GH_COARSE),  // coarse
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(2), psy::GH_FINE));    // fine
  static constexpr auto operates_on = psy::CELL_COLUMN;

  static constexpr std::size_t column_scratch_bytes(const int levels) {
    return lfric::column_array_bytes<Real>(levels);
  }
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::CellMap& cell_map, const psy::out<Real>& coarse,
                               const psy::in_fine<Real>& fine) const {
    const int ndf = fine.ndf();
    const Real denom = Real(1) / static_cast<Real>(cell_map.ncpc_x() * cell_map.ncpc_y());
    const int top_df = col.nlayers - 2 + ndf;
    LFRIC_COLUMN_SCRATCH(col);
    LFRIC_COLUMN_ARRAY(Real, coarse_value, column_levels);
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

  static constexpr std::size_t column_scratch_bytes(const int levels) {
    return lfric::column_array_bytes<Real>(levels);
  }
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::CellMap& cell_map, const psy::out<Real>& coarse,
                               const psy::in_fine<Real>& fine, const psy::in_fine<Real>& mask_fine) const {
    const int ndf = fine.ndf();
    Real non_zero_cells = 0;
    for (int y = 0; y < cell_map.ncpc_y(); ++y)
      for (int x = 0; x < cell_map.ncpc_x(); ++x)
        non_zero_cells = non_zero_cells + mask_fine(cell_map(x, y), ndf - 1, 0);
    const Real denom = non_zero_cells > Real(0.5) ? Real(1) / non_zero_cells : Real(1);
    const int top_df = col.nlayers - 2 + ndf;
    LFRIC_COLUMN_SCRATCH(col);
    LFRIC_COLUMN_ARRAY(Real, coarse_value, column_levels);
    for (int k = 0; k <= top_df; ++k) coarse_value[k] = 0;
    for (int y = 0; y < cell_map.ncpc_y(); ++y)
      for (int x = 0; x < cell_map.ncpc_x(); ++x)
        for (int k = 0; k <= top_df; ++k)
          coarse_value[k] = coarse_value[k] + mask_fine(cell_map(x, y), 0, 0) * fine(cell_map(x, y), 0, k) * denom;
    for (int k = 0; k <= top_df; ++k) coarse(0, k) = coarse_value[k];
  }
};

// Port of restrict_masked_w2_kernel_code: each coarse face gets the mean of the fine faces lying on it whose mask
// is set (the fine cells along that side of the coarse cell; all of them for the bottom face, whose column runs
// to the lid). The metadata names W2broken for the coarse field; the algorithm gives it the W2 mask.
// (sci_restrict_masked_w2_kernel_mod.F90, restrict_masked_w2_kernel_type)
struct restrict_masked_w2_kernel {
  static constexpr const char* name = "restrict_masked_w2";
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_WRITE, psy::W2broken, psy::GH_COARSE),   // coarse_field
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(2), psy::GH_FINE),  // fine_field
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(2), psy::GH_FINE)); // mask_fine
  static constexpr auto operates_on = psy::CELL_COLUMN;
  static constexpr bool w2broken_takes_w2 = true;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::CellMap& cell_map, const psy::out<>& coarse_field,
                               const psy::in_fine<>& fine_field, const psy::in_fine<>& mask_fine) const {
    constexpr int W = 0, S = 1, E = 2, N = 3, B = 4;  // the reference cube's faces
    constexpr int n_faces = 5;
    const int face_order[n_faces] = {W, S, E, N, B};
    const int nlayers = col.nlayers, nx = cell_map.ncpc_x(), ny = cell_map.ncpc_y();
    int x_idx_start[n_faces], x_idx_end[n_faces], y_idx_start[n_faces], y_idx_end[n_faces];
    r_def scaling[n_faces];
    for (int face = 0; face < n_faces; ++face) {
      const int df = face_order[face];
      x_idx_start[df] = 0;
      x_idx_end[df] = nx - 1;
      y_idx_start[df] = 0;
      y_idx_end[df] = ny - 1;
      if (df == N) y_idx_end[df] = 0;
      if (df == S) y_idx_start[df] = ny - 1;
      if (df == W) x_idx_end[df] = 0;
      if (df == E) x_idx_start[df] = nx - 1;
    }
    // Calculate denominator
    for (int face = 0; face < n_faces; ++face) {
      const int df = face_order[face];
      r_def non_zero_cells = 0.0;
      for (int y = y_idx_start[df]; y <= y_idx_end[df]; ++y)
        for (int x = x_idx_start[df]; x <= x_idx_end[df]; ++x)
          non_zero_cells = non_zero_cells + mask_fine(cell_map(x, y), df, 0);
      scaling[df] = non_zero_cells > 0.1 ? 1.0 / non_zero_cells : 1.0;
    }
    // Horizontal components, then the vertical one (the bottom face's column, up to the lid)
    for (int face = 0; face < n_faces; ++face) {
      const int df = face_order[face];
      const int ktop = df == B ? nlayers : nlayers - 1;
      for (int k = 0; k <= ktop; ++k) {
        r_def new_coarse = 0.0;
        for (int y = y_idx_start[df]; y <= y_idx_end[df]; ++y)
          for (int x = x_idx_start[df]; x <= x_idx_end[df]; ++x)
            new_coarse = new_coarse + mask_fine(cell_map(x, y), df, 0) * fine_field(cell_map(x, y), df, k);
        coarse_field(df, k) = new_coarse * scaling[df];
      }
    }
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
