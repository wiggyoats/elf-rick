// Mirror of rad_ccf (lfric_atm interface_modules): physical constants for SOCRATES (all double).
// repsilon is set from planet_constants_mod by set_socrates_constants() (call planet_constants_mod::init first).
#pragma once

#include "physics/um/modules/planet_constants_mod.hpp"

namespace lfric::physics::rad_ccf {

constexpr double k_boltzmann = 1.3804e-23;          // boltzmann
constexpr double n_avogadro = 6.022e23;             // avogadro
constexpr double stefan_boltzmann = 5.670374419e-08;
constexpr double h_planck = 6.626070150e-34;        // planck_constant
constexpr double c_light = 2.99792458e+08;          // speed_of_light
constexpr double pi = 3.14159265358979323846;       // 4.0_r_def*atan(1.0_r_def)
constexpr double rho_water = 1000.0;                // density_h2o
constexpr double seconds_per_day = 86400.0;
constexpr double mol_weight_air = 2.8966e-2;        // relative_molecular_mass_dry_air
inline double repsilon = 0.0;

inline void set_socrates_constants() { repsilon = planet_constants_mod::repsilon; }

}  // namespace lfric::physics::rad_ccf
