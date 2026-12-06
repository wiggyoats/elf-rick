// module casim_runtime (casim_runtime.f90)
#pragma once

#include "physics/casim/mphys_parameters.hpp"

namespace lfric::physics::casim::casim_runtime {

inline int i_here = 0;
inline int j_here = 0;
inline int k_here = 0;

inline double casim_time = mphys_parameters::zero_real_wp;
inline double casim_smax = 1.5;
inline double casim_smax_limit_time = 1.0e20;

}  // namespace lfric::physics::casim::casim_runtime
