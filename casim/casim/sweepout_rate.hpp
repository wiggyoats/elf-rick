// Port of CASIM sweepout_rate.f90 (module sweepout_rate). The Fortran optional logical `mass_weight`
// is a pointer (nullptr when absent).
#pragma once
#include "physics/casim/casim_common.hpp"
#include "physics/casim/mphys_parameters.hpp"

namespace lfric::physics::casim {

double sweepout(double n0, double lam, double mu, const hydro_params& params, double rho,
                const bool* mass_weight = nullptr);
double sweepout_1m2m(double n0, double lam, const hydro_params& params, double rho,
                     const bool* mass_weight = nullptr);
double binary_collection(double n0_Xin, double lam_X, double mu_X, double n0_Yin, double lam_Y, double mu_Y,
                         const hydro_params& params_X, const hydro_params& params_Y, double rho,
                         const bool* mass_weight = nullptr);
double binary_collection_1m2m(double n0_Xin, double lam_X, double n0_Yin, double lam_Y,
                              const hydro_params& params_X, const hydro_params& params_Y, double rho,
                              const bool* mass_weight = nullptr);

}  // namespace lfric::physics::casim
