// Transfers between the meshes of a multigrid hierarchy: the loops that run LFRic's restrict_scalar_* and
// prolong_scalar_* inter-grid kernels (components/science/intergrid_kernels.hpp). Fields are in a lowest-order scalar space
// (W3) on a coarse mesh and the next finer one.
#pragma once

#include <Kokkos_Core.hpp>

#include <stdexcept>

#include "components/driver/coordinates.hpp"
#include "infrastructure/field.hpp"
#include "infrastructure/invoke.hpp"
#include "infrastructure/psy.hpp"
#include "components/science/intergrid_kernels.hpp"
#include "components/science/kernels.hpp"

namespace lfric::ops {

namespace detail {
template <class Real>
void check_restrict_layers(const FieldT<Real>& coarse, const char* what) {
  if (coarse.fs().nlayers() - 1 + coarse.fs().ndf() > kernels::max_restrict_layers)
    throw std::runtime_error(std::string(what) + ": too many layers for the kernel");
}
}  // namespace detail

// coarse = the mean of fine over each coarse cell. Owned coarse cells only;
// the cells they cover are owned by the same process.
template <class Real>
void restrict_scalar_unweighted(const FieldT<Real>& coarse, const FieldT<Real>& fine, const MeshMap& map) {
  detail::check_restrict_layers(coarse, "restrict_scalar_unweighted");
  psy::invoke(kernels::restrict_scalar_unweighted_kernel<Real>{}, coarse, fine, map);
}

// fine += coarse, copied to every fine cell under each coarse cell.
template <class Real>
void prolong_scalar_unweighted(const FieldT<Real>& fine, const FieldT<Real>& coarse, const MeshMap& map) {
  psy::invoke(kernels::prolong_scalar_unweighted_kernel<Real>{}, fine, coarse, map);
}

// The masked versions (limited-area models).
template <class Real>
void restrict_scalar_masked(const FieldT<Real>& coarse, const FieldT<Real>& fine, const FieldT<Real>& mask,
                            const MeshMap& map) {
  detail::check_restrict_layers(coarse, "restrict_scalar_masked");
  psy::invoke(kernels::restrict_scalar_masked_kernel<Real>{}, coarse, fine, mask, map);
}

template <class Real>
void prolong_scalar_masked(const FieldT<Real>& fine, const FieldT<Real>& coarse, const FieldT<Real>& mask,
                           const MeshMap& map) {
  psy::invoke(kernels::prolong_scalar_masked_kernel<Real>{}, fine, coarse, mask, map);
}

}  // namespace lfric::ops
