// Mirror of nvegparm (JULES): emis_nvg (jules_nvegparm namelist).
#pragma once

#include <vector>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::nvegparm {

inline std::vector<double> emis_nvg;

inline void init(const lfric::NamelistFile& nml) { emis_nvg = nml.get_real_list("jules_nvegparm", "emis_nvg_io"); }

}  // namespace lfric::physics::nvegparm
