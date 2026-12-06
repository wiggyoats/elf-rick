// Port of CASIM ventfac.f90 (module ventfac): bulk ventilation factors.
#pragma once
#include "physics/casim/casim_common.hpp"
#include "physics/casim/mphys_parameters.hpp"

namespace lfric::physics::casim {

// ventilation_3M (ventfac.f90)
void ventilation_3m(int ixy_inner, int k, double& V, double n0, double lam, double mu, const hydro_params& params);
// ventilation_1M_2M (ventfac.f90)
void ventilation_1m_2m(int ixy_inner, int k, double& V, double n0, double lam, double mu, const hydro_params& params);

}  // namespace lfric::physics::casim
