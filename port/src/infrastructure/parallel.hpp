// Thin wrapper over MPI, standing in for LFRic's lfric_mpi_mod.
#pragma once

#include <mpi.h>

#include <cstdlib>

namespace lfric::parallel {

// Starts MPI. Before doing so it tells the hardware-discovery library (hwloc)
// used by Open MPI not to probe for GPUs, unless the caller has set its own
// HWLOC_COMPONENTS. The port does no GPU work through MPI, and hwloc's "gl"
// component, which asks the display server about GPUs, was found to hang an
// MPI program started without mpirun on the development machine.
inline void init(int* argc, char*** argv) {
  setenv("HWLOC_COMPONENTS", "-gl,-opencl,-cuda,-nvml", 0);
  MPI_Init(argc, argv);
}

inline void finalize() { MPI_Finalize(); }

inline MPI_Comm comm() { return MPI_COMM_WORLD; }

inline int rank() {
  int r = 0;
  MPI_Comm_rank(comm(), &r);
  return r;
}

inline int size() {
  int s = 1;
  MPI_Comm_size(comm(), &s);
  return s;
}

// Reductions over all ranks, as LFRic's global_sum / global_min / global_max.
inline double global_sum(double local) {
  double global = 0.0;
  MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_SUM, comm());
  return global;
}
inline double global_min(double local) {
  double global = 0.0;
  MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_MIN, comm());
  return global;
}
inline double global_max(double local) {
  double global = 0.0;
  MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_MAX, comm());
  return global;
}

}  // namespace lfric::parallel
