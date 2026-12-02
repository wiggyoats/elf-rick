// Transfers between the meshes of a multigrid hierarchy: ports of the LFRic
// restrict_scalar_unweighted and prolong_scalar_unweighted kernels and the
// loops that run them. Fields are in a lowest-order scalar space (W3) on a
// coarse mesh and the next finer one.
#pragma once

#include <Kokkos_Core.hpp>

#include "driver/coordinates.hpp"
#include "infrastructure/field.hpp"
#include "infrastructure/psy.hpp"
#include "science/kernels.hpp"

namespace lfric::kernels {

inline constexpr int max_restrict_layers = 512;

// Port of restrict_scalar_unweighted_code: each coarse value is the mean of
// the fine values in the cells it covers. As in the Fortran, each fine value
// is multiplied by 1/n before it is added.
template <class Coarse, class Fine>
KOKKOS_INLINE_FUNCTION void restrict_scalar_unweighted_code(const int coarse_cell, const int nlayers,
                                                            const Kokkos::View<const int***>& cell_map,
                                                            const int ncpc_x, const int ncpc_y, const Coarse& coarse,
                                                            const Fine& fine, const int ndf, const Dofmap& map_coarse,
                                                            const Dofmap& map_fine) {
  using Real = typename Coarse::non_const_value_type;
  const Real denom = Real(1) / static_cast<Real>(ncpc_x * ncpc_y);
  const int top_df = nlayers - 2 + ndf;
  Real coarse_value[max_restrict_layers];
  for (int k = 0; k <= top_df; ++k) coarse_value[k] = 0;
  for (int y = 0; y < ncpc_y; ++y)
    for (int x = 0; x < ncpc_x; ++x) {
      const int fine_dof = map_fine(cell_map(coarse_cell, x, y), 0);
      for (int k = 0; k <= top_df; ++k) {
        const Real share = fine(fine_dof + k) * denom;
        coarse_value[k] = coarse_value[k] + share;
      }
    }
  for (int k = 0; k <= top_df; ++k) coarse(map_coarse(coarse_cell, 0) + k) = coarse_value[k];
}

// Port of prolong_scalar_unweighted_code: add each coarse value to every fine
// cell it covers.
template <class Fine, class Coarse>
KOKKOS_INLINE_FUNCTION void prolong_scalar_unweighted_code(const int coarse_cell, const int nlayers,
                                                           const Kokkos::View<const int***>& cell_map,
                                                           const int ncpc_x, const int ncpc_y, const Fine& fine,
                                                           const Coarse& coarse, const int ndf,
                                                           const Dofmap& map_fine, const Dofmap& map_coarse) {
  const int top_df = nlayers - 2 + ndf;
  for (int y = 0; y < ncpc_y; ++y)
    for (int x = 0; x < ncpc_x; ++x) {
      const int fine_dof = map_fine(cell_map(coarse_cell, x, y), 0);
      for (int k = 0; k <= top_df; ++k)
        fine(fine_dof + k) = fine(fine_dof + k) + coarse(map_coarse(coarse_cell, 0) + k);
    }
}

// Port of restrict_scalar_masked_code: the mean over the covered fine cells
// whose mask is set (a limited-area model's solver mask).
template <class Coarse, class Fine, class Mask>
KOKKOS_INLINE_FUNCTION void restrict_scalar_masked_code(const int coarse_cell, const int nlayers,
                                                        const Kokkos::View<const int***>& cell_map, const int ncpc_x,
                                                        const int ncpc_y, const Coarse& coarse, const Fine& fine,
                                                        const Mask& mask_fine, const int ndf, const Dofmap& map_coarse,
                                                        const Dofmap& map_fine) {
  using Real = typename Coarse::non_const_value_type;
  Real non_zero_cells = 0;
  for (int y = 0; y < ncpc_y; ++y)
    for (int x = 0; x < ncpc_x; ++x) non_zero_cells = non_zero_cells + mask_fine(map_fine(cell_map(coarse_cell, x, y), ndf - 1));
  const Real denom = non_zero_cells > Real(0.5) ? Real(1) / non_zero_cells : Real(1);
  const int top_df = nlayers - 2 + ndf;
  Real coarse_value[max_restrict_layers];
  for (int k = 0; k <= top_df; ++k) coarse_value[k] = 0;
  for (int y = 0; y < ncpc_y; ++y)
    for (int x = 0; x < ncpc_x; ++x) {
      const int fine_dof = map_fine(cell_map(coarse_cell, x, y), 0);
      for (int k = 0; k <= top_df; ++k)
        coarse_value[k] = coarse_value[k] + mask_fine(fine_dof) * fine(fine_dof + k) * denom;
    }
  for (int k = 0; k <= top_df; ++k) coarse(map_coarse(coarse_cell, 0) + k) = coarse_value[k];
}

// Port of prolong_scalar_masked_code.
template <class Fine, class Coarse, class Mask>
KOKKOS_INLINE_FUNCTION void prolong_scalar_masked_code(const int coarse_cell, const int nlayers,
                                                       const Kokkos::View<const int***>& cell_map, const int ncpc_x,
                                                       const int ncpc_y, const Fine& fine, const Coarse& coarse,
                                                       const Mask& mask_fine, const int ndf, const Dofmap& map_fine,
                                                       const Dofmap& map_coarse) {
  const int top_df = nlayers - 2 + ndf;
  for (int y = 0; y < ncpc_y; ++y)
    for (int x = 0; x < ncpc_x; ++x) {
      const int fine_dof = map_fine(cell_map(coarse_cell, x, y), 0);
      for (int k = 0; k <= top_df; ++k)
        fine(fine_dof + k) = fine(fine_dof + k) + mask_fine(fine_dof) * coarse(map_coarse(coarse_cell, 0) + k);
    }
}

}  // namespace lfric::kernels

namespace lfric::ops {

// coarse = the mean of fine over each coarse cell. Owned coarse cells only;
// the cells they cover are owned by the same process.
template <class Real>
void restrict_scalar_unweighted(const FieldT<Real>& coarse, const FieldT<Real>& fine, const MeshMap& map) {
  const auto cd = coarse.data();
  const Kokkos::View<const Real*> fd = fine.data();
  const kernels::Dofmap map_coarse = coarse.fs().dofmap(), map_fine = fine.fs().dofmap();
  const auto cell_map = map.cell_map;
  const int nlayers = coarse.fs().nlayers(), ndf = coarse.fs().ndf(), ncpc_x = map.ncpc_x, ncpc_y = map.ncpc_y;
  if (nlayers - 1 + ndf > kernels::max_restrict_layers)
    throw std::runtime_error("restrict_scalar_unweighted: too many layers for the kernel");
  psy::for_each_cell(
      "restrict_scalar_unweighted", coarse.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        kernels::restrict_scalar_unweighted_code(cell, nlayers, cell_map, ncpc_x, ncpc_y, cd, fd, ndf, map_coarse,
                                                 map_fine);
      });
  coarse.set_dirty();
}

// fine += coarse, copied to every fine cell under each coarse cell.
template <class Real>
void prolong_scalar_unweighted(const FieldT<Real>& fine, const FieldT<Real>& coarse, const MeshMap& map) {
  const auto fd = fine.data();
  const Kokkos::View<const Real*> cd = coarse.data();
  const kernels::Dofmap map_coarse = coarse.fs().dofmap(), map_fine = fine.fs().dofmap();
  const auto cell_map = map.cell_map;
  const int nlayers = coarse.fs().nlayers(), ndf = coarse.fs().ndf(), ncpc_x = map.ncpc_x, ncpc_y = map.ncpc_y;
  psy::for_each_cell(
      "prolong_scalar_unweighted", coarse.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        kernels::prolong_scalar_unweighted_code(cell, nlayers, cell_map, ncpc_x, ncpc_y, fd, cd, ndf, map_fine,
                                                map_coarse);
      });
  fine.set_dirty();
}

// The masked versions (limited-area models).
template <class Real>
void restrict_scalar_masked(const FieldT<Real>& coarse, const FieldT<Real>& fine, const FieldT<Real>& mask,
                            const MeshMap& map) {
  const auto cd = coarse.data();
  const Kokkos::View<const Real*> fd = fine.data(), md = mask.data();
  const kernels::Dofmap map_coarse = coarse.fs().dofmap(), map_fine = fine.fs().dofmap();
  const auto cell_map = map.cell_map;
  const int nlayers = coarse.fs().nlayers(), ndf = coarse.fs().ndf(), ncpc_x = map.ncpc_x, ncpc_y = map.ncpc_y;
  if (nlayers - 1 + ndf > kernels::max_restrict_layers)
    throw std::runtime_error("restrict_scalar_masked: too many layers for the kernel");
  psy::for_each_cell(
      "restrict_scalar_masked", coarse.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        kernels::restrict_scalar_masked_code(cell, nlayers, cell_map, ncpc_x, ncpc_y, cd, fd, md, ndf, map_coarse,
                                             map_fine);
      });
  coarse.set_dirty();
}

template <class Real>
void prolong_scalar_masked(const FieldT<Real>& fine, const FieldT<Real>& coarse, const FieldT<Real>& mask,
                           const MeshMap& map) {
  const auto fd = fine.data();
  const Kokkos::View<const Real*> cd = coarse.data(), md = mask.data();
  const kernels::Dofmap map_coarse = coarse.fs().dofmap(), map_fine = fine.fs().dofmap();
  const auto cell_map = map.cell_map;
  const int nlayers = coarse.fs().nlayers(), ndf = coarse.fs().ndf(), ncpc_x = map.ncpc_x, ncpc_y = map.ncpc_y;
  psy::for_each_cell(
      "prolong_scalar_masked", coarse.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        kernels::prolong_scalar_masked_code(cell, nlayers, cell_map, ncpc_x, ncpc_y, fd, cd, md, ndf, map_fine,
                                            map_coarse);
      });
  fine.set_dirty();
}

}  // namespace lfric::ops
