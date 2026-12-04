// process_urban_kernel_mod (JULES urban surface)
#pragma once

#include <cstdint>

namespace lfric::physics {

void process_urban_code(int32_t nlayers, const double* urbwrr, const double* urbhwr, const double* urbhgt,
                        double* urbztm, double* urbdisp, const double* urbemisw, const double* urbemisr,
                        double* urbemisc, int32_t ndf_2d, int32_t undf_2d, const int32_t* map_2d);

}  // namespace lfric::physics
