// module thresholds (thresholds.f90)
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics::casim::thresholds {
inline double th_small = 1.0e-9;  // small theta increment
inline double qv_small = 1.0e-9;  // small vapour
inline double ql_small = 1.0e-9;  // small cloud mass
inline double qr_small = 1.0e-9;  // small rain mass
inline double nl_small = 1e-6;  // small cloud number
inline double nr_small = 10.0;  // small rain number
inline double m3r_small = 1.0e-25;  // small rain moment 3! obsolete
inline double qi_small = 1.0e-10;  // small ice mass
inline double ni_small = 1.0e-6;  // small ice number
inline double qs_small = 1.0e-10;  // small snow mass
inline double ns_small = 1.0e-6;  // small snow number
inline double m3s_small = 1.0e-25;  // small snow moment 3! obsolete
inline double qg_small = 1.0e-10;  // small graupel mass
inline double ng_small = 1.0e-6;  // small graupel number
inline double m3g_small = 1.0e-25;  // small graupel moment 3
inline double cfliq_small = 1e-3;  // small liquid cloudfraction
inline double th_tidy = 0.0;  // tidy theta increment
inline double qv_tidy = 0.0;  // tidy vapour
inline double ql_tidy = 1.0e-10;  // tidy cloud mass
inline double qr_tidy = 1.0e-10;  // tidy rain mass
inline double nl_tidy = 1.0e-6;  // tidy cloud number
inline double nr_tidy = 1.0;  // tidy rain number
inline double m3r_tidy = 1.0e-30;  // tidy rain moment 3! obsolete
inline double qi_tidy = 1.0e-10;  // tidy ice mass
inline double ni_tidy = 1.0e-6;  // tidy ice number
inline double qs_tidy = 1.0e-10;  // tidy snow mass
inline double ns_tidy = 1.0e-6;  // tidy snow number
inline double m3s_tidy = 1.0e-30;  // tidy snow moment 3! obsolete
inline double qg_tidy = 1.0e-10;  // tidy graupel mass
inline double ng_tidy = 1.0e-6;  // tidy graupel number
inline double m3g_tidy = 1.0e-30;  // tidy graupel moment 3 ! obsolete
inline double ccn_tidy = 0.1e0;  // tidy ccn number
inline double qi_sig = 1.0e-5;  // sig ice mass
inline double qg_sig = 1.0e-4;  // sig graupel mass
inline double qs_sig = 1.0e-5;  // sig snow mass
inline double ql_sig = 1.0e-4;  // sig cloud mass
inline double qr_sig = 1.0e-4;  // sig rain mass).)
inline double qi_large = 1.0e-1;  // large ice mass
inline double qg_large = 1.0e-1;  // large graupel mass
inline double qs_large = 1.0e-1;  // large snow mass
inline double ql_large = 1.0e-1;  // large cloud mass
inline double qr_large = 1.0e-1;  // large rain mass
inline double ni_large = 1.0e10;  // large ice mass
inline double ng_large = 1.0e10;  // large graupel mass
inline double ns_large = 1.0e10;  // large snow mass
inline double nl_large = 1.0e10;  // large cloud mass
inline double nr_large = 1.0e10;  // large rain mass
inline double ss_small = 1.0e-3;  // small sub/supersaturation (fraction)
inline double w_small = 1.0e-3;  // small w for droplet activation
inline double rn_min = 1.0e-6;  // minimum rain number
inline double aeromass_small = 1.0e-25;  // small aerosol mass (kg/kg)
inline double aeronumber_small = 1.0e-6;  // small aerosol number (/kg)
inline A1<double> thresh_tidy;  // Tiny values which can be tidied away
inline A1<double> thresh_small;  // Small values which we require to bother with some processes
inline A1<double> thresh_sig;  // Significant values needed for some processes
inline A1<double> thresh_large;  // Large values - may be a potential problem
inline A1<double> thresh_atidy;  // Tiny values which can be tidied away for aerosol

}  // namespace lfric::physics::casim::thresholds
