// Port of CASIM which_mode_to_use.f90 (module which_mode_to_use).
#pragma once
#include "physics/casim/casim_common.hpp"

namespace lfric::physics::casim {

namespace which_mode_to_use {
inline constexpr int imethod = 1;  // method to use
inline constexpr int iold_method = 1;
inline constexpr int isimple_method = 2;  // simple method
inline constexpr double r_thresh_fixed = 0.5e-6;  // [m] for simple method
inline double max_accumulation_mean_radius = 0.25e-6;
inline double min_coarse_mean_radius = 1.0e-6;
}  // namespace which_mode_to_use

// which_mode (which_mode_to_use.f90): dm1, dm2, dn1, dn2 are intent(out)
void which_mode(double dm, double dn, double r1_in, double r2_in, double density, double sigma, double& dm1,
                double& dm2, double& dn1, double& dn2);

}  // namespace lfric::physics::casim
