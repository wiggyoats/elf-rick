#include "infrastructure/halo_exchange.hpp"

#include <cstdint>
#include <stdexcept>
#include <string>
#include <unordered_map>

#include "infrastructure/function_space.hpp"
#include "infrastructure/parallel.hpp"

namespace lfric {

HaloRouting::HaloRouting(const FunctionSpace& fs, const int depth) {
  const int nranks = parallel::size();
  const int me = parallel::rank();
  if (nranks == 1) return;

  const int first_halo = fs.last_dof_owned();
  const int num_wanted = fs.last_dof_halo(depth) - first_halo;
  const auto& gid = fs.global_dof_id();

  // The global ids this process wants filled, in local dof order.
  std::vector<std::int64_t> wanted(num_wanted);
  for (int i = 0; i < num_wanted; ++i) {
    wanted[i] = gid[first_halo + i];
    if (wanted[i] < 0) throw std::runtime_error("Halo dof without a global id in function space routing");
  }

  // Every process learns what every other process wants.
  std::vector<int> counts(nranks), displs(nranks + 1, 0);
  MPI_Allgather(&num_wanted, 1, MPI_INT, counts.data(), 1, MPI_INT, parallel::comm());
  for (int r = 0; r < nranks; ++r) displs[r + 1] = displs[r] + counts[r];
  std::vector<std::int64_t> all_wanted(displs[nranks]);
  MPI_Allgatherv(wanted.data(), num_wanted, MPI_INT64_T, all_wanted.data(), counts.data(), displs.data(), MPI_INT64_T,
                 parallel::comm());

  // For each other process, which of its wanted dofs this one owns, and
  // where they sit in that process's list.
  std::unordered_map<std::int64_t, int> owned;
  owned.reserve(first_halo);
  for (int df = 0; df < first_halo; ++df)
    if (gid[df] >= 0) owned.emplace(gid[df], df);

  std::vector<std::vector<int>> send_dofs(nranks), positions(nranks);
  for (int r = 0; r < nranks; ++r) {
    if (r == me) continue;
    for (int i = 0; i < counts[r]; ++i) {
      const auto found = owned.find(all_wanted[displs[r] + i]);
      if (found == owned.end()) continue;
      send_dofs[r].push_back(found->second);
      positions[r].push_back(i);
    }
  }

  // Tell each process which of its wanted dofs to expect from here.
  std::vector<int> send_counts(nranks), recv_counts(nranks);
  for (int r = 0; r < nranks; ++r) send_counts[r] = static_cast<int>(positions[r].size());
  MPI_Alltoall(send_counts.data(), 1, MPI_INT, recv_counts.data(), 1, MPI_INT, parallel::comm());

  std::vector<std::vector<int>> recv_positions(nranks);
  std::vector<MPI_Request> requests;
  for (int r = 0; r < nranks; ++r) {
    if (recv_counts[r] > 0) {
      recv_positions[r].resize(recv_counts[r]);
      requests.emplace_back();
      MPI_Irecv(recv_positions[r].data(), recv_counts[r], MPI_INT, r, 100, parallel::comm(), &requests.back());
    }
  }
  for (int r = 0; r < nranks; ++r)
    if (send_counts[r] > 0) {
      requests.emplace_back();
      MPI_Isend(positions[r].data(), send_counts[r], MPI_INT, r, 100, parallel::comm(), &requests.back());
    }
  MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);

  int covered = 0;
  for (int r = 0; r < nranks; ++r) {
    if (send_counts[r] == 0 && recv_counts[r] == 0) continue;
    Neighbour n;
    n.rank = r;
    n.send_dofs = std::move(send_dofs[r]);
    for (int pos : recv_positions[r]) n.recv_dofs.push_back(first_halo + pos);
    covered += static_cast<int>(n.recv_dofs.size());
    neighbours_.push_back(std::move(n));
  }
  if (covered != num_wanted)
    throw std::runtime_error("Halo routing: " + std::to_string(num_wanted - covered) + " halo dofs have no owner");
}

}  // namespace lfric
