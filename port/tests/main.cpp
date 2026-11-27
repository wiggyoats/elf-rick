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
  lfric::parallel::finalize();
  return result;
}
