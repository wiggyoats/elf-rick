// module mphys_constants (mphys_constants.f90). Plain `real` are double (-fdefault-real-8).
// Variables whose Fortran declaration has capitals are also available under a lowercase alias.
#pragma once

namespace lfric::physics::casim::mphys_constants {

constexpr double rhow = 997.0;

inline double rho0 = 1.22;  // reference density

inline double fixed_cloud_number = 150.0 * 1.0e6;
inline double fixed_rain_number = 5.0e3;
inline double fixed_rain_mu = 0.0;

inline double fixed_ice_number = 1000.0;

inline double fixed_snow_number = 500.0;
inline double fixed_snow_mu = 0.0;

inline double fixed_graupel_number = 500.0;
inline double fixed_graupel_mu = 0.0;

inline double fixed_aerosol_number = 50.0 * 1.0e6;
inline double fixed_aerosol_rm = 0.05 * 1.0e-6;
inline double fixed_aerosol_sigma = 1.5;
inline double fixed_aerosol_density = 1777.0;

inline double cp = 1005.0;

inline double visair = 1.44E-5;  // kinematic viscosity of air
inline double Cwater = 4180.0;   // specific heat capacity of liquid water
inline double Cice = 2100.0;     // specific heat capacity of ice

inline double Mw = 0.18015e-1;  // Molecular weight of water  [kg mol-1]
inline double zetasa = 0.8e-1;  // Surface tension at solution-air interface
inline double Ru = 8.314472;    // Universal gas constant
inline double Rd = 287.05;      // gas constant for dry air
inline double Rv = 461.5100164; // gas constant for water vapour (matched the UM)
inline double mp_eps = 1.6077;  // (Rv/Rd)
inline double repsilon = 0.62198;
inline double Dv = 0.226e-4;    // diffusivity of water vapour in air
constexpr double Lv = 0.2501e7; // Latent heat of vapourization
constexpr double Ls = 0.2835e7; // Latent heat of sublimation
constexpr double Lf = Ls - Lv;  // Latent heat of fusion
inline double ka = 0.243e-1;    // thermal conductivity of air
inline double g = 9.8;          // gravitational acceleration ms-2
inline double SIGLV = 8.0e-02;  // Liquid water-air surface tension [N m-1]

constexpr double pi = 3.14159265358979323846;  // pi (as used in UM)

inline double m3_to_cm3 = 1.0e-6;  // Conversion factor from [m-3] to [cm-3]

// lowercase aliases of the capitalised Fortran names
inline double& cwater = Cwater;
inline double& cice = Cice;
inline double& mw = Mw;
inline double& ru = Ru;
inline double& rd = Rd;
inline double& rv = Rv;
inline double& dv = Dv;
constexpr double lv = Lv;
constexpr double ls = Ls;
constexpr double lf = Lf;
inline double& siglv = SIGLV;

}  // namespace lfric::physics::casim::mphys_constants
