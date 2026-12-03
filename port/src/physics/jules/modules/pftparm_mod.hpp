// Mirror of pftparm (JULES): emis_pft.
//
// The jules_pftparm namelist group is repeated once per plant functional type
// in configuration.nml; jules_pftparm_init_mod places occurrence n at the pft
// index named by its pft_name_io.
#pragma once

#include <stdexcept>
#include <string>
#include <vector>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::pftparm {

inline std::vector<double> emis_pft;

// emis_pft(i) from the &jules_pftparm groups; idempotent.
inline void init(const lfric::NamelistFile& nml) {
  emis_pft.assign(nml.get_int("jules_surface_types", "npft"), 0.0);
  for (int n = 0; n < nml.group_count("jules_pftparm"); ++n) {
    const lfric::NamelistFile g = nml.instance("jules_pftparm", n);
    const std::string name = g.get_string("jules_pftparm", "pft_name_io");
    int i = 0;
    for (const char* k : {"brd_leaf", "ndl_leaf", "c3_grass", "c4_grass", "shrub"})
      if (name == k) i = nml.get_int("jules_surface_types", k);
    if (i < 1 || i > int(emis_pft.size())) throw std::runtime_error("pftparm: pft name " + name + " not recognised");
    emis_pft[i - 1] = g.get_real("jules_pftparm", "emis_pft_io");
  }
}

}  // namespace lfric::physics::pftparm
