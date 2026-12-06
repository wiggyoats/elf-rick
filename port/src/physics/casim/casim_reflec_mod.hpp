// casim_reflec_mod (casim_reflec_mod.f90): radar reflectivity constants. casim_reflec itself is not ported.
#pragma once
#include "physics/casim/casim_common.hpp"

namespace lfric::physics::casim {

namespace casim_reflec_mod {
constexpr double kliq = 0.93;
constexpr double kice = 0.174;
constexpr double mm6m3 = 1.0e18;
constexpr double ref_lim = -35.0;  // dBZ
constexpr double ref_lim_lin = 3.1623e-4;
constexpr double mr_lim = 1.0e-8;

inline double kgraup = 0.0;  // Reflectivity prefactor due to graupel (uninitialised in the Fortran)
inline double krain = 0.0;
inline double kclw = 0.0;
inline double kice_a = 0.0;
inline double kice_c = 0.0;

inline bool l_reflec_warn = true;
}  // namespace casim_reflec_mod

void setup_reflec_constants();

void casim_reflec(int ixy_inner, int points, int nq, V1<double> rho, V2<double> qfields, V2<double> cffields,
                  V1<double> dbz_tot_c, V1<double> dbz_g_c, V1<double> dbz_i_c, V1<double> dbz_i2_c,
                  V1<double> dbz_l_c, V1<double> dbz_r_c);

}  // namespace lfric::physics::casim
