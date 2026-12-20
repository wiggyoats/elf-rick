// Mirror of visbty_constants_mod (UM atmosphere_service/visbty_constants_mod.f90): the visibility parameters
// (all real_umphys, i.e. double; the products are evaluated left to right as the Fortran's constant expressions are).
#pragma once

#include "science/physics_schemes/um/modules/conversions_mod.hpp"

namespace lfric::physics::visbty_constants_mod {

constexpr double onethird = 1.0 / 3.0;
constexpr double fourthirds = 4 * onethird;
constexpr int n_vis_thresh = 2;
constexpr double visfog = 1000.0;
constexpr double vismist = 5000.0;
constexpr double vis_thresh[n_vis_thresh] = {visfog, vismist};
constexpr double liminalcontrast = 0.05;
constexpr double lnliminalcontrast = -2.99573;
constexpr double recipvisair = 1.0e-5;
constexpr double n0 = 200.0e7;
constexpr double b0 = 0.14;
constexpr double radius0 = 0.11e-6;
constexpr double rho_aerosol = 1700.0;
constexpr double rho_air = 1.0;
constexpr double beta0 = 1.5 * conversions_mod::pi;
constexpr double a0 = 1.2e-9;
constexpr double m0 = fourthirds * conversions_mod::pi * radius0 * radius0 * radius0 * (rho_aerosol / rho_air) * n0;
constexpr double power = 1.0 / 6.0;
constexpr double visfactor = -lnliminalcontrast / beta0;
constexpr double aero0 = 0.1;
constexpr double aeromax = 200.0;

}  // namespace lfric::physics::visbty_constants_mod
