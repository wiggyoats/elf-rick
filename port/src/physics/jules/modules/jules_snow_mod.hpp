// Mirror of jules_snow_mod (JULES): nsmax (set to 3 in jules_physics_init_mod).
#pragma once

#include <sstream>
#include <string>
#include <vector>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::jules_snow_mod {

inline int nsmax = 3;
inline double rho_snow_const = 250.0, maskd = 50.0, snow_hcon = 0.1495;
inline bool l_snowdep_surf = true, l_snow_nocan_hc = true;  // jules_physics_init_mod:380
// snowtherm / sparm
constexpr int ip_snow_cond_yen81 = 0, ip_snow_cond_calonne11 = 1;
inline int i_snow_cond_parm = ip_snow_cond_calonne11;  // jules_physics_init_mod: i_snow_cond_parm = 1
inline double snowloadlai = 4.4;
inline int frac_snow_subl_melt = 1;

// cansnowtile(1:npft) = cansnowpft(1:npft) and unload_rate_u(1:npft), from the jules_snow namelist
// (jules_physics_init_mod; check_jules_snow). Tiles beyond npft are .false. / 0.
inline std::vector<bool> cansnowtile;
inline std::vector<double> unload_rate_u;

inline void init_canopy_snow(const lfric::NamelistFile& nml) {
  cansnowtile.clear();
  const auto raw = nml.raw("jules_snow", "cansnowpft");
  if (raw) {
    std::stringstream ss(*raw);
    std::string tok;
    while (std::getline(ss, tok, ',')) {
      if (tok.find_first_not_of(" \t\r\n") == std::string::npos) continue;
      cansnowtile.push_back(tok.find('t') != std::string::npos || tok.find('T') != std::string::npos);
    }
  }
  unload_rate_u = nml.get_real_list("jules_snow", "unload_rate_u");
}

}  // namespace lfric::physics::jules_snow_mod
