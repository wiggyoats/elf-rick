#pragma once
#include <cstdint>

namespace lfric::physics {

// methox_kernel_mod: methane-oxidation water-vapour increment (ECMWF method).
void methox_code(int32_t nlayers, double* dmv_methox, const double* m_v, double dt, int32_t ndf_wth,
                 int32_t undf_wth, const int32_t* map_wth);

}  // namespace lfric::physics
