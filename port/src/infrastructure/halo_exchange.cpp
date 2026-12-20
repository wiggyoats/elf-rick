#include "infrastructure/halo_exchange.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <stdexcept>
#include <string>
#include <unordered_map>

#include "infrastructure/function_space.hpp"
#include "infrastructure/parallel.hpp"
#include "infrastructure/psy.hpp"

#if __has_include(<mpi-ext.h>)
#include <mpi-ext.h>
#endif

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


// ---------------------------------------------------------------------------------------------------------------
// The exchange itself

namespace {

template <class Real>
MPI_Datatype mpi_type() {
  static_assert(!std::is_integral<Real>::value || sizeof(Real) == sizeof(int), "halo exchange of integers: int only");
  return std::is_integral<Real>::value ? MPI_INT : sizeof(Real) == sizeof(float) ? MPI_FLOAT : MPI_DOUBLE;
}

// Whether the exchange hands MPI device buffers (CUDA-aware MPI). LFRIC_GPU_AWARE_MPI=1 forces it on, =0 off; =test
// runs the same gather, send, receive and scatter sequence with managed-memory buffers (usable with any MPI, which
// sees plain host-readable pointers) to check the device code on a machine whose MPI is not CUDA-aware. Unset, the
// mode is detected: Open MPI's MPIX_Query_cuda_support(), or the variables that Cray MPICH and MVAPICH2 set for their
// GPU support. Without CUDA the host path is always used.
enum class GpuMpi { off, aware, test };
GpuMpi gpu_aware_mpi_mode() {
#ifdef KOKKOS_ENABLE_CUDA
  static const GpuMpi mode = [] {
    if (const char* e = std::getenv("LFRIC_GPU_AWARE_MPI")) {
      if (std::strcmp(e, "test") == 0) return GpuMpi::test;
      return std::strcmp(e, "0") == 0 || std::strcmp(e, "off") == 0 ? GpuMpi::off : GpuMpi::aware;
    }
#if defined(MPIX_CUDA_AWARE_SUPPORT)
    if (MPIX_Query_cuda_support() == 1) return GpuMpi::aware;
#endif
    const char* mpich = std::getenv("MPICH_GPU_SUPPORT_ENABLED");
    const char* mv2 = std::getenv("MV2_USE_CUDA");
    if ((mpich && std::strcmp(mpich, "1") == 0) || (mv2 && std::strcmp(mv2, "1") == 0)) return GpuMpi::aware;
    return GpuMpi::off;
  }();
  return mode;
#else
  return GpuMpi::off;
#endif
}

#ifdef KOKKOS_ENABLE_CUDA
}  // namespace
namespace halo_detail {  // (named: nvcc kernels take no types from an unnamed namespace)
template <class Real>
struct Gather {
  lfric::View<Real*> d;
  lfric::View<int*> idx;
  Real* buf;
  KOKKOS_INLINE_FUNCTION void operator()(const int j) const { buf[j] = d(idx(j)); }
};
template <class Real>
struct Scatter {
  lfric::View<Real*> d;
  lfric::View<int*> idx;
  const Real* buf;
  KOKKOS_INLINE_FUNCTION void operator()(const int j) const { d(idx(j)) = buf[j]; }
};
}  // namespace halo_detail
namespace {

// Send and receive buffers: one pair per process, grown on demand and never freed (an exchange finishes before the
// next starts, and the process ends soon after the last).
struct Buffers {
  char* send = nullptr;
  char* recv = nullptr;
  std::size_t capacity = 0;
  void reserve(const std::size_t bytes, const bool managed) {
    if (bytes <= capacity) return;
    std::size_t cap = std::max<std::size_t>(bytes, 2 * capacity);
    Kokkos::fence();  // the old buffers are idle (an exchange ends with a fence)
    if (send) cudaFree(send);
    if (recv) cudaFree(recv);
    send = recv = nullptr;
    auto alloc = [&](char*& p) {
      const cudaError_t e = managed ? cudaMallocManaged(reinterpret_cast<void**>(&p), cap) : cudaMalloc(reinterpret_cast<void**>(&p), cap);
      if (e != cudaSuccess) throw std::runtime_error(std::string("halo exchange buffer: ") + cudaGetErrorString(e));
    };
    alloc(send);
    alloc(recv);
    capacity = cap;
  }
};
Buffers& buffers() {
  static Buffers* b = new Buffers;
  return *b;
}
#endif

}  // namespace

struct HaloRouting::DeviceRoute {
  std::vector<std::size_t> send_off, recv_off;  // per neighbour, in values
  lfric::View<int*> send_idx, recv_idx;
};

template <class Real>
void HaloRouting::exchange(const lfric::View<Real*>& data) const {
  if (neighbours_.empty()) return;
#ifdef KOKKOS_ENABLE_CUDA
  if (gpu_aware_mpi_mode() != GpuMpi::off) {
    exchange_device(data);
    return;
  }
#endif
  exchange_host(data);
}

template <class Real>
void HaloRouting::exchange_host(const lfric::View<Real*>& data) const {
  const MPI_Datatype type = mpi_type<Real>();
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

template <class Real>
void HaloRouting::exchange_device(const lfric::View<Real*>& data) const {
#ifdef KOKKOS_ENABLE_CUDA
  static std::mutex route_mutex;
  if (!device_) {
    const std::lock_guard<std::mutex> lock(route_mutex);
    if (!device_) {
      auto r = std::make_shared<DeviceRoute>();
      std::size_t nsend = 0, nrecv = 0;
      for (const Neighbour& n : neighbours_) {
        r->send_off.push_back(nsend);
        r->recv_off.push_back(nrecv);
        nsend += n.send_dofs.size();
        nrecv += n.recv_dofs.size();
      }
      r->send_idx = lfric::View<int*>("halo_send_idx", nsend);
      r->recv_idx = lfric::View<int*>("halo_recv_idx", nrecv);
      for (std::size_t i = 0; i < neighbours_.size(); ++i) {
        std::copy(neighbours_[i].send_dofs.begin(), neighbours_[i].send_dofs.end(), r->send_idx.data() + r->send_off[i]);
        std::copy(neighbours_[i].recv_dofs.begin(), neighbours_[i].recv_dofs.end(), r->recv_idx.data() + r->recv_off[i]);
      }
      device_ = std::move(r);
    }
  }
  const DeviceRoute& r = *device_;
  const std::size_t nsend = r.send_idx.extent(0), nrecv = r.recv_idx.extent(0);
  const MPI_Datatype type = mpi_type<Real>();

  Buffers& b = buffers();
  b.reserve(std::max(nsend, nrecv) * sizeof(Real), gpu_aware_mpi_mode() == GpuMpi::test);
  Real* sbuf = reinterpret_cast<Real*>(b.send);
  Real* rbuf = reinterpret_cast<Real*>(b.recv);

  // Gather the owned values every neighbour wants (the loops of psy::for_each_dof, written out: a pure copy).
  psy::prefetch_view(data, true);
  psy::prefetch_view(r.send_idx, true);
  psy::prefetch_view(r.recv_idx, true);
  {
    psy::prof::Timer timer("halo:gather");
    Kokkos::parallel_for("halo_gather", Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace>(0, static_cast<int>(nsend)),
                         halo_detail::Gather<Real>{data, r.send_idx, sbuf});
    psy::fence_after_loop();  // MPI reads the buffer next
  }

  std::vector<MPI_Request> requests;
  requests.reserve(2 * neighbours_.size());
  for (std::size_t i = 0; i < neighbours_.size(); ++i) {
    const Neighbour& n = neighbours_[i];
    if (n.recv_dofs.empty()) continue;
    requests.emplace_back();
    MPI_Irecv(rbuf + r.recv_off[i], static_cast<int>(n.recv_dofs.size()), type, n.rank, 200, MPI_COMM_WORLD, &requests.back());
  }
  for (std::size_t i = 0; i < neighbours_.size(); ++i) {
    const Neighbour& n = neighbours_[i];
    if (n.send_dofs.empty()) continue;
    requests.emplace_back();
    MPI_Isend(sbuf + r.send_off[i], static_cast<int>(n.send_dofs.size()), type, n.rank, 200, MPI_COMM_WORLD, &requests.back());
  }
  MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);

  {
    psy::prof::Timer timer("halo:scatter");
    Kokkos::parallel_for("halo_scatter", Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace>(0, static_cast<int>(nrecv)),
                         halo_detail::Scatter<Real>{data, r.recv_idx, rbuf});
    psy::fence_after_loop();
  }
#else
  exchange_host(data);
#endif
}

template void HaloRouting::exchange<double>(const lfric::View<double*>&) const;
template void HaloRouting::exchange<float>(const lfric::View<float*>&) const;
template void HaloRouting::exchange<int>(const lfric::View<int*>&) const;

}  // namespace lfric
