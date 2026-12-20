// [mpirun -n N] gravity_wave <configuration.nml> [--reference-order] [Kokkos options]
//
// --reference-order  run shared-write loops and reductions in the same order
//                    as the unthreaded Fortran, for bit-for-bit comparison.
#include <Kokkos_Core.hpp>

#include <chrono>
#include <cstdio>
#include <cstring>
#include <exception>
#include <string>

#include "applications/gravity_wave/gravity_wave.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/parallel.hpp"
#include "infrastructure/psy.hpp"

namespace {

int run(int argc, char* argv[]) {
  const std::string program_name = "gravity_wave";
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
    gravity_wave::Model model;
    model.config = lfric::Config::from_file(filename);
    model.settings = gravity_wave::Settings::from_file(filename);

    auto& logger = lfric::Logger::instance();
    logger.set_parallel(program_name, lfric::parallel::rank(), lfric::parallel::size());
    const std::string level = model.config.logging.run_log_level;
    logger.set_level(level == "trace"   ? lfric::LogLevel::Trace
                     : level == "debug" ? lfric::LogLevel::Debug
                     : level == "warning" ? lfric::LogLevel::Warning
                                          : lfric::LogLevel::Info);
    lfric::log_event(std::string("Kokkos execution space: ") + Kokkos::DefaultExecutionSpace::name() + ", " +
                     std::to_string(Kokkos::DefaultExecutionSpace().concurrency()) + " thread(s), " +
                     std::to_string(lfric::parallel::size()) + " MPI rank(s)" +
                     (lfric::psy::options().reference_order ? ", reference order" : ""));

    const auto t0 = clock::now();
    gravity_wave::initialise(program_name, model);
    const auto t1 = clock::now();
    for (int ts = model.config.time.timestep_start; ts <= model.config.time.timestep_end; ++ts) {
      logger.set_timestep(ts);
      gravity_wave::step(program_name, model, ts);
    }
    Kokkos::fence();
    const auto t2 = clock::now();
    logger.set_timestep(0);
    gravity_wave::finalise(program_name, model);

    const auto seconds = [](auto d) { return std::chrono::duration<double>(d).count(); };
    char timing[160];
    std::snprintf(timing, sizeof timing, "Timing: initialise %.3f s, time steps %.3f s", seconds(t1 - t0),
                  seconds(t2 - t1));
    lfric::log_event(timing);
    logger.close();
  } catch (const std::exception& e) {
    std::fprintf(stderr, "gravity_wave failed: %s\n", e.what());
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
