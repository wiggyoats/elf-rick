// [mpirun -n N] simple_diffusion <configuration.nml> [--reference-order] [Kokkos options]
//
// --reference-order  run shared-write loops and reductions in the same order
//                    as the unthreaded Fortran, for bit-for-bit comparison.
#include <Kokkos_Core.hpp>

#include <chrono>
#include <cstdio>
#include <cstring>
#include <exception>
#include <string>

#include "applications/simple_diffusion/simple_diffusion.hpp"
#include "support/fortran_format.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/parallel.hpp"
#include "infrastructure/psy.hpp"

namespace {

int run(int argc, char* argv[]) {
  const std::string program_name = "simple_diffusion";

  std::string filename;
  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "--reference-order") == 0)
      lfric::psy::options().reference_order = true;
    else if (argv[i][0] != '-')
      filename = argv[i];
  }
  if (filename.empty()) {
    std::fprintf(stderr, "usage: %s <configuration.nml> [--reference-order]\n", argv[0]);
    return 2;
  }

  try {
    using clock = std::chrono::steady_clock;
    simple_diffusion::Model model;
    model.config = lfric::Config::from_file(filename);

    auto& logger = lfric::Logger::instance();
    logger.set_parallel(program_name, lfric::parallel::rank(), lfric::parallel::size());
    const std::string level = model.config.logging.run_log_level;
    logger.set_level(level == "trace"   ? lfric::LogLevel::Trace
                     : level == "debug" ? lfric::LogLevel::Debug
                     : level == "warning" ? lfric::LogLevel::Warning
                                          : lfric::LogLevel::Info);
    lfric::log_event("Runtime message logging severity set to log level: " +
                     std::string(level == "trace" ? "TRACE" : level == "debug" ? "DEBUG" : "INFO"));
    lfric::log_event(std::string("Kokkos execution space: ") + Kokkos::DefaultExecutionSpace::name() + ", " +
                     std::to_string(Kokkos::DefaultExecutionSpace().concurrency()) + " thread(s), " +
                     std::to_string(lfric::parallel::size()) + " MPI rank(s)" +
                     (lfric::psy::options().reference_order ? ", reference order" : ""));

    const auto t0 = clock::now();
    simple_diffusion::initialise(program_name, model);
    const auto t1 = clock::now();

    // The model clock: timestep_start .. timestep_end inclusive.
    for (int ts = model.config.time.timestep_start; ts <= model.config.time.timestep_end; ++ts) {
      logger.set_timestep(ts);
      simple_diffusion::step(program_name, model);
    }
    Kokkos::fence();
    const auto t2 = clock::now();

    const double checksum = simple_diffusion::finalise(program_name, model);
    logger.set_timestep(0);
    const auto seconds = [](auto d) { return std::chrono::duration<double>(d).count(); };
    char timing[160];
    std::snprintf(timing, sizeof timing, "Timing: initialise %.3f s, time steps %.3f s", seconds(t1 - t0),
                  seconds(t2 - t1));
    lfric::log_event(timing);
    lfric::log_event("Inner product checksum simple_diffusion_field_1 = " + lfric::fortran_z16(checksum));
    logger.close();
  } catch (const std::exception& e) {
    std::fprintf(stderr, "simple_diffusion failed: %s\n", e.what());
    MPI_Abort(lfric::parallel::comm(), 1);
  }
  return 0;
}

}  // namespace

int main(int argc, char* argv[]) {
  lfric::parallel::init(&argc, &argv);
  int status = 0;
  {
    Kokkos::ScopeGuard kokkos(argc, argv);
    status = run(argc, argv);
  }
  lfric::parallel::finalize();
  return status;
}
