// The UM's saturation table for kernels that run on the device (qsat_device.cpp).
#pragma once

namespace lfric::physics::devphys {

// qsat_data_real64_mod::es_wat / es in managed memory (read on the device).
const double* qsat_es_wat();

}  // namespace lfric::physics::devphys
