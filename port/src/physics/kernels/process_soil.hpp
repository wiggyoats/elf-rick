#pragma once
#include <cstdint>

namespace lfric::physics {

// process_soil_kernel_mod: process_soil_code (arguments as the Fortran).
void process_soil_code(int32_t nlayers, const double* soil_moist_sat, const double* soil_moist_wilt,
                       const double* mean_topog_index, const double* stdev_topog_index, double* a_sat_frac,
                       double* c_sat_frac, double* a_wet_frac, double* c_wet_frac, const double* clapp_horn_b,
                       const double* soil_suction_sat, const double* soil_temperature, double* soil_moisture,
                       double* unfrozen_soil_moisture, double* frozen_soil_moisture, int32_t ndf_2d, int32_t undf_2d,
                       const int32_t* map_2d, int32_t ndf_soil, int32_t undf_soil, const int32_t* map_soil);

}  // namespace lfric::physics
