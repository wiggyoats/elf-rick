// Halo exchange for fields. LFRic delegates this to the YAXT library; this is
// a self-contained replacement built on plain MPI.
//
// Each dof has one owning process. A routing table pairs every halo dof a
// process holds with the owner's copy, matched by global dof id, and an
// exchange copies the owners' values into the halos.
#pragma once

#include <memory>
#include <type_traits>

#include <Kokkos_Core.hpp>
#include <mpi.h>

#include <vector>

#include "infrastructure/constants.hpp"

namespace lfric {

class FunctionSpace;

class HaloRouting {
 public:
  // Routing for the halo dofs of `fs` out to halo `depth` (1-based).
  HaloRouting(const FunctionSpace& fs, int depth);

  // Overwrites halo values of `data` with the owning processes' values. On a CUDA build whose MPI takes device
  // pointers (see gpu_aware_mpi_mode in halo_exchange.cpp), the owned values are gathered on the device into a
  // device buffer, sent from there, received into another device buffer and scattered on the device; otherwise the
  // exchange goes through the host. Both move the same values.
  template <class Real>
  void exchange(const lfric::View<Real*>& data) const;

  int num_neighbours() const { return static_cast<int>(neighbours_.size()); }

 private:
  struct Neighbour {
    int rank;
    std::vector<int> send_dofs;  // owned dofs this process sends
    std::vector<int> recv_dofs;  // halo dofs this process receives
  };
  std::vector<Neighbour> neighbours_;

  // The same lists, concatenated in neighbour order, for the device gather and scatter (built on first use).
  struct DeviceRoute;
  mutable std::shared_ptr<DeviceRoute> device_;
  template <class Real>
  void exchange_host(const lfric::View<Real*>& data) const;
  template <class Real>
  void exchange_device(const lfric::View<Real*>& data) const;
};

}  // namespace lfric
