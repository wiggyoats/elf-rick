// rand_seed_kernel_mod: a per-column random-number seed from position and time.
#include "interfaces/socrates_interface/kernel/rand_seed.hpp"

#include <cstdlib>

#include "infrastructure/constants.hpp"
#include "support/column_chunks.hpp"
#include "support/kcap.hpp"

namespace lfric::physics {

void rand_seed_code(int32_t /*nlayers*/, int32_t* rand_seed, const double* latitude, const double* longitude,
                    int32_t year, int32_t day_of_year, int32_t second_of_day, int32_t seeds_per_degree,
                    int32_t /*ndf*/, int32_t /*undf*/, const int32_t* map) {
  // 32-bit integer arithmetic that wraps on overflow, as the Fortran build does.
  auto w = [](uint32_t x) { return int32_t(x); };
  auto mul = [&](int32_t a, int32_t b) { return w(uint32_t(a) * uint32_t(b)); };
  auto add = [&](int32_t a, int32_t b) { return w(uint32_t(a) + uint32_t(b)); };
  const int32_t a = int32_t((latitude[map[0] - 1] * radians_to_degrees + 90.0) * seeds_per_degree);
  const int32_t b = int32_t(longitude[map[0] - 1] * radians_to_degrees * seeds_per_degree);
  const int32_t c = mul(mul(b, 180), seeds_per_degree);
  const int32_t d = mul(add(mul(std::abs(year - 2000), 366), day_of_year), 86400);
  rand_seed[map[0] - 1] = add(add(add(a, c), d), second_of_day);
}

namespace {

void run(kcap::Record& r, const kcap::Context&) {
  const int32_t ndf = r.i4s("ndf_ads1_rand_seed");
  // The cells are independent (each writes only its own column), so they run in parallel.
  host_parallel_for("rand_seed_cells", r.i4s("kcap_loop_start"), r.i4s("kcap_loop_stop") + 1, [&](const int32_t cell) {
    rand_seed_code(r.i4s("nlayers_rand_seed"), r.i4("rand_seed_data"), r.r8("latitude_data"),
                   r.r8("longitude_data"), r.i4s("year"), r.i4s("day_of_year"), r.i4s("second_of_day"),
                   r.i4s("per_deg_lat"), ndf, r.i4s("undf_ads1_rand_seed"),
                   r.i4("map_ads1_rand_seed") + std::size_t(cell - 1) * ndf);
  });
}

}  // namespace

LFRIC_KCAP_KERNEL("rand_seed", run);

}  // namespace lfric::physics
