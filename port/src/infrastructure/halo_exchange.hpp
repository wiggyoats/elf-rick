// Halo exchange for fields. LFRic delegates this to the YAXT library; this is
// a self-contained replacement built on plain MPI.
//
// Each dof has one owning process. A routing table pairs every halo dof a
// process holds with the owner's copy, matched by global dof id, and an
// exchange copies the owners' values into the halos.
#pragma once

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

  // Overwrites halo values of `data` with the owning processes' values.
  template <class Real>
  void exchange(const Kokkos::View<Real*>& data) const {
    if (neighbours_.empty()) return;
    const MPI_Datatype type = std::is_integral<Real>::value ? MPI_INT : sizeof(Real) == sizeof(float) ? MPI_FLOAT : MPI_DOUBLE;
    static_assert(!std::is_integral<Real>::value || sizeof(Real) == sizeof(int), "halo exchange of integers: int only");
    auto host = Kokkos::create_mirror_view(data);
    Kokkos::deep_copy(host, data);

    std::vector<std::vector<Real>> send(neighbours_.size()), recv(neighbours_.size());
    std::vector<MPI_Request> requests;
    requests.reserve(2 * neighbours_.size());
    for (std::size_t i = 0; i < neighbours_.size(); ++i) {
      const Neighbour& n = neighbours_[i];
      if (n.recv_dofs.empty()) continue;
      recv[i].resize(n.recv_dofs.size());
      requests.emplace_back();
      MPI_Irecv(recv[i].data(), static_cast<int>(recv[i].size()), type, n.rank, 200, MPI_COMM_WORLD, &requests.back());
    }
    for (std::size_t i = 0; i < neighbours_.size(); ++i) {
      const Neighbour& n = neighbours_[i];
      if (n.send_dofs.empty()) continue;
      send[i].resize(n.send_dofs.size());
      for (std::size_t j = 0; j < n.send_dofs.size(); ++j) send[i][j] = host(n.send_dofs[j]);
      requests.emplace_back();
      MPI_Isend(send[i].data(), static_cast<int>(send[i].size()), type, n.rank, 200, MPI_COMM_WORLD, &requests.back());
    }
    MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);

    for (std::size_t i = 0; i < neighbours_.size(); ++i)
      for (std::size_t j = 0; j < neighbours_[i].recv_dofs.size(); ++j) host(neighbours_[i].recv_dofs[j]) = recv[i][j];
    Kokkos::deep_copy(data, host);
  }

  int num_neighbours() const { return static_cast<int>(neighbours_.size()); }

 private:
  struct Neighbour {
    int rank;
    std::vector<int> send_dofs;  // owned dofs this process sends
    std::vector<int> recv_dofs;  // halo dofs this process receives
  };
  std::vector<Neighbour> neighbours_;
};

}  // namespace lfric
