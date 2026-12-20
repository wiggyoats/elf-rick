#pragma once
#include <cstdint>

namespace lfric::physics {

// set_thermodynamic_kernel_mod: set_thermodynamic_code (arguments as the Fortran).
void set_thermodynamic_code(int32_t nlayers, const double* exner_w3, const double* exner_wtheta,
                            const double* theta_wtheta, const double* theta_w3, const double* rho_wtheta,
                            const double* dz_wtheta, const double* temperature_wth, const double* moist_mass_fac,
                            double* d_mass_wtheta, double* layer_heat_capacity_wtheta,
                            double* t_layer_boundaries, double p_zero, double kappa, double gravity, double cp,
                            int32_t ndf_w3, int32_t undf_w3, const int32_t* map_w3, int32_t ndf_wtheta,
                            int32_t undf_wtheta, const int32_t* map_wtheta, int32_t ndf_flux, int32_t undf_flux,
                            const int32_t* map_flux);

}  // namespace lfric::physics
