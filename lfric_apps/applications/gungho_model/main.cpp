// [mpirun -n N] gungho_model <configuration.nml> [--reference-order] [--program-name=NAME] [Kokkos options]
//
// --program-name=NAME  the name the Fortran app of the same configuration has
//                    (default gungho_model; lfric_atm for lfric_atm's cases): the
//                    checksums are written to NAME-checksums.txt.
//
// --reference-order  run shared-write loops and reductions in the same order
//                    as the unthreaded Fortran, for bit-for-bit comparison.
#include <Kokkos_Core.hpp>

#include <chrono>
#include <cstdio>
#include <cstring>
#include <exception>
#include <string>

#include "applications/gungho_model/gungho_model.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/parallel.hpp"
#include "infrastructure/psy.hpp"

namespace {

int run(int argc, char* argv[]) {
  std::string program_name = "gungho_model";
  std::string filename;
  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "--reference-order") == 0)
      lfric::psy::options().reference_order = true;
    else if (std::strncmp(argv[i], "--program-name=", 15) == 0)
      program_name = argv[i] + 15;
    else if (argv[i][0] != '-')
      filename = argv[i];
  }
  if (filename.empty()) {
    std::fprintf(stderr, "usage: %s <configuration.nml> [--reference-order] [--program-name=NAME]\n", argv[0]);
    return 2;
  }

  try {
    using clock = std::chrono::steady_clock;
    gungho_model::Model model;
    model.config = lfric::Config::from_file(filename);
    model.settings = gungho_model::Settings::from_file(filename);
    model.config_path = filename;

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
    gungho_model::initialise(program_name, model);
    const auto t1 = clock::now();
    for (int ts = model.config.time.timestep_start; ts <= model.config.time.timestep_end; ++ts) {
      logger.set_timestep(ts);
      gungho_model::step(program_name, model, ts);
    }
    Kokkos::fence();
    const auto t2 = clock::now();
    logger.set_timestep(0);
    gungho_model::finalise(program_name, model);

    const auto seconds = [](auto d) { return std::chrono::duration<double>(d).count(); };
    char timing[160];
    std::snprintf(timing, sizeof timing, "Timing: initialise %.3f s, time steps %.3f s", seconds(t1 - t0),
                  seconds(t2 - t1));
    lfric::log_event(timing);
    logger.close();
  } catch (const std::exception& e) {
    std::fprintf(stderr, "gungho_model failed: %s\n", e.what());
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
