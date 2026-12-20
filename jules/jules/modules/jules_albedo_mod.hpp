// Module items the JULES albedo routines (jules_land_albedo, albpft, albsnow_ts, canyonalb, jules_ssi_albedo)
// read and the other module mirrors do not hold. Namespaces are reopened here so that the generated code's
// `using jules_snow_mod::cnr_g;` etc. work; the values are those jules_physics_init_mod / the module
// declarations give (idempotent init_albedo(nml)). Include this header after the mirrors it extends.
#pragma once

#include <sstream>
#include <string>
#include <vector>

#include "infrastructure/namelist.hpp"
#include "physics/jules/modules/jules_snow_mod.hpp"
#include "physics/jules/modules/jules_surface_types_mod.hpp"
#include "physics/um/farray.hpp"

namespace lfric::physics {

namespace jules_albedo_mod {
constexpr double rmdi = -32768.0 * 32768.0;
inline std::vector<double> list_real(const lfric::NamelistFile& nml, const char* g, const char* k) {
  return nml.get_real_list(g, k);
}
}  // namespace jules_albedo_mod

namespace pftparm {
// lai_alb_lim (spectral albedo: minimum LAI) and the limits used when scaling to observed albedo
// (absent from the LFRic namelist: rmdi).
inline std::vector<double> lai_alb_lim, omegal, omnirl, alparl, alnirl, omegau, omniru, alparu, alniru;
inline void init_albedo(const lfric::NamelistFile& nml) {
  const int npft = nml.get_int("jules_surface_types", "npft");
  for (auto* v : {&lai_alb_lim, &omegal, &omnirl, &alparl, &alnirl, &omegau, &omniru, &alparu, &alniru})
    v->assign(npft, jules_albedo_mod::rmdi);
  for (int n = 0; n < nml.group_count("jules_pftparm"); ++n) {
    const lfric::NamelistFile g = nml.instance("jules_pftparm", n);
    const std::string name = g.get_string("jules_pftparm", "pft_name_io");
    int i = 0;
    for (const char* k : {"brd_leaf", "ndl_leaf", "c3_grass", "c4_grass", "shrub"})
      if (name == k) i = nml.get_int("jules_surface_types", k);
    if (i < 1 || i > npft) throw std::runtime_error("pftparm: pft name " + name + " not recognised");
    if (g.raw("jules_pftparm", "lai_alb_lim_io")) lai_alb_lim[i - 1] = g.get_real("jules_pftparm", "lai_alb_lim_io");
    for (std::size_t q = 0; q < 8; ++q) {
      static const char* const keys[8] = {"omegal_io", "omnirl_io", "alparl_io", "alnirl_io", "omegau_io", "omniru_io", "alparu_io", "alniru_io"};
      std::vector<double>* const vs[8] = {&omegal, &omnirl, &alparl, &alnirl, &omegau, &omniru, &alparu, &alniru};
      if (g.raw("jules_pftparm", keys[q])) (*vs[q])[i - 1] = g.get_real("jules_pftparm", keys[q]);
    }
  }
}
}  // namespace pftparm

namespace nvegparm {
inline std::vector<double> albsnf_nvg, albsnf_nvgl, albsnf_nvgu, albsnc_nvg;
inline void init_albedo(const lfric::NamelistFile& nml) {
  albsnf_nvg = nml.get_real_list("jules_nvegparm", "albsnf_nvg_io");
  albsnc_nvg = nml.get_real_list("jules_nvegparm", "albsnc_nvg_io");
  albsnf_nvgl.assign(albsnf_nvg.size(), jules_albedo_mod::rmdi);
  albsnf_nvgu.assign(albsnf_nvg.size(), jules_albedo_mod::rmdi);
  if (nml.raw("jules_nvegparm", "albsnf_nvgl_io")) albsnf_nvgl = nml.get_real_list("jules_nvegparm", "albsnf_nvgl_io");
  if (nml.raw("jules_nvegparm", "albsnf_nvgu_io")) albsnf_nvgu = nml.get_real_list("jules_nvegparm", "albsnf_nvgu_io");
}
}  // namespace nvegparm

namespace jules_snow_mod {
// parameters of the prognostic spectral snow albedo with the embedded canopy scheme (module declarations)
inline double cnr_g_data[4] = {0.900396, 0.00143416, 0.947363, 0.00570307};
inline V2<double> cnr_g{cnr_g_data, 1, 2, 1};
inline double cnr_om_data[12] = {0.000869870, 0.000194185, 1.09046e-05, 0.0, 0.2709248, 0.0,
                                 0.103851,    0.0201497,   0.00101678,  0.0, 0.4306217, 0.0};
inline V3<double> cnr_om{cnr_om_data, 1, 3, 1, 2, 1};
inline double amax[2] = {0.98, 0.7}, aicemax[2] = {0.78, 0.36};
inline double dce = 2.4848e-7;
inline double rho_snow_fresh = 100.0, rho_firn_albedo = 550.0;
inline std::vector<double> can_clump, lai_alb_lim_sn, n_lai_exposed;
// jules_physics_init_mod, the jules_snow part used by the albedo
inline void init_albedo(const lfric::NamelistFile& nml) {
  const int npft = nml.get_int("jules_surface_types", "npft");
  can_clump = nml.get_real_list("jules_snow", "can_clump");
  n_lai_exposed = nml.get_real_list("jules_snow", "n_lai_exposed");
  rho_snow_fresh = nml.get_real("jules_snow", "rho_snow_fresh");
  if (npft != 5) throw std::runtime_error("jules_snow_mod: lai_alb_lim_sn is set for npft = 5 only");
  lai_alb_lim_sn = {1.0, 1.0, 0.1, 0.1, 0.1};
}
}  // namespace jules_snow_mod

namespace jules_radiation_mod {
inline bool l_embedded_snow = true, l_mask_snow_orog = true, l_snow_albedo = false;  // jules_physics_init_mod
}

namespace jules_science_fixes_mod {
inline bool l_fix_albsnow_ts = true;  // jules_physics_init_mod
}

namespace jules_urban_mod {
// l_moruses_albedo_surft(urban_canyon) = l_moruses_albedo (when l_urban2t)
inline std::vector<bool> l_moruses_albedo_surft;
inline void init_albedo(const lfric::NamelistFile& nml) {
  l_moruses_albedo_surft.assign(100, false);
  if (nml.get_logical("jules_surface", "l_urban2t", false) && nml.get_logical("jules_urban", "l_moruses_albedo", false))
    l_moruses_albedo_surft[jules_surface_types_mod::urban_canyon - 1] = true;
}
}  // namespace jules_urban_mod


}  // namespace lfric::physics
