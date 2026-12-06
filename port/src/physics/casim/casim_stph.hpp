// module casim_stph (casim_stph.f90)
#pragma once

namespace lfric::physics::casim::casim_stph {

inline bool l_rp2_casim = false;  // Switch for RP scheme
inline double snow_a_x_rp = 12.0;
inline double ice_a_x_rp = 6000000.0;
inline double mpof_casim_rp = 0.5;  // mixed-phase overlap factor
inline double fixed_cloud_number_rp = 150.0 * 1.0e6;

}  // namespace lfric::physics::casim::casim_stph
