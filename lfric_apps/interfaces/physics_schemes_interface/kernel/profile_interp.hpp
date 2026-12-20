#pragma once
#include <cstdint>


namespace lfric::physics {

// Module variables of profile_interp_kernel_mod, set by the calling algorithms.
inline double profile_data[100], profile_heights[100];
inline int32_t profile_size = 0;

// profile_interp_kernel_mod: profile_interp_code (arguments as the Fortran).
void profile_interp_code(int32_t nlayers, double* field, const double* height, bool profile_extrap,
                         int32_t ndf, int32_t undf, const int32_t* map);

}  // namespace lfric::physics
