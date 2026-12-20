// Entry point for tests that are run under mpirun.
#include <Kokkos_Core.hpp>
#include <catch2/catch_session.hpp>

#include "infrastructure/parallel.hpp"

int main(int argc, char* argv[]) {
  lfric::parallel::init(&argc, &argv);
  int result = 0;
  {
    Kokkos::ScopeGuard kokkos;
    result = Catch::Session().run(argc, argv);
  }
  // Report failure on any rank as failure of the whole run.
  int any = 0;
  MPI_Allreduce(&result, &any, 1, MPI_INT, MPI_MAX, lfric::parallel::comm());
  lfric::parallel::finalize();
  return any;
}
