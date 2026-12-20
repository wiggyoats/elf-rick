#pragma once
#include <cstdint>

namespace lfric::physics {

// rand_seed_kernel_mod: rand_seed_code (arguments as the Fortran).
void rand_seed_code(int32_t nlayers, int32_t* rand_seed, const double* latitude, const double* longitude,
                    int32_t year, int32_t day_of_year, int32_t second_of_day, int32_t seeds_per_degree,
                    int32_t ndf, int32_t undf, const int32_t* map);

}  // namespace lfric::physics
