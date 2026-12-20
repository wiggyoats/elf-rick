// Mirror of nvegparm (JULES): emis_nvg (jules_nvegparm namelist).
#pragma once

#include <vector>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::nvegparm {

inline std::vector<double> emis_nvg;
// sparm (nvg_sparm_jls_mod)
inline std::vector<double> catch_nvg, z0_nvg;
inline std::vector<bool> l_z0_nvg;  // nvegparm_alloc sets all .true.
// physiol: ch_nvg, gs_nvg, vf_nvg (0-based: element n-1 is non-vegetated type n)
inline std::vector<double> ch_nvg, gs_nvg, vf_nvg;

inline void init(const lfric::NamelistFile& nml) {
  emis_nvg = nml.get_real_list("jules_nvegparm", "emis_nvg_io");
  catch_nvg = nml.get_real_list("jules_nvegparm", "catch_nvg_io");
  z0_nvg = nml.get_real_list("jules_nvegparm", "z0_nvg_io");
  l_z0_nvg.assign(emis_nvg.size(), true);
  ch_nvg = nml.get_real_list("jules_nvegparm", "ch_nvg_io");
  gs_nvg = nml.get_real_list("jules_nvegparm", "gs_nvg_io");
  vf_nvg = nml.get_real_list("jules_nvegparm", "vf_nvg_io");
}

}  // namespace lfric::physics::nvegparm

// ---- added for infiltration_rate (HYD_A) ----
namespace lfric::physics::nvegparm {
inline std::vector<double> infil_nvg;  // 0-based: element n-1 is non-vegetated type n
inline void init_infil(const lfric::NamelistFile& nml) {
  infil_nvg = nml.get_real_list("jules_nvegparm", "infil_nvg_io");
}
}  // namespace lfric::physics::nvegparm
