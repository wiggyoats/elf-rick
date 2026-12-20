// Mirror of jules_soil_mod (JULES): dzsoil (set in jules_physics_init_mod, sm_levels = 4).
#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics::jules_soil_mod {

inline constexpr int sm_levels = 4;
inline double dzsoil[sm_levels] = {0.1, 0.25, 0.65, 2.0};
// heat_con: soilhc_method = 2 (jules_physics_init_mod); thermal conductivities of air, ice, water (W/m/K)
inline int soilhc_method = 2;
constexpr double hcair = 0.025, hcice = 2.24, hcwat = 0.56;

// ---- added for soil_htc / ice_htc (HYD_B): parameters of jules_soil_mod ----
constexpr int mmax = 3;
constexpr double facur = 0.01, gamma_t = 1.0, tacur = 0.00000;
inline bool l_bedrock = false;  // module default .false. (all test cases: l_bedrock = F)

}  // namespace lfric::physics::jules_soil_mod

// ---- added for hydrol / soil_hyd / darcy_ch / soilmc (HYD_A) ----
// Module defaults of jules_soil_mod; jules_physics_init_mod sets l_dpsids_dsdz, l_soil_sat_down, l_vg_soil from the
// jules_soil namelist, soilhc_method = 2, confrac = 0.3, cs_min = 1e-6, zsmc = zst = 1.0. l_holdwater (.false.),
// gamma_w (1.0) and ns_deep (imdi, only used with l_bedrock) are not set by LFRic.
namespace lfric::physics::jules_soil_mod {
inline bool l_vg_soil = false, l_dpsids_dsdz = false, l_soil_sat_down = false, l_holdwater = false;
constexpr double gamma_w = 1.0;
inline int ns_deep = -32768;
inline double zsmc = -32768.0 * 32768.0, zst = -32768.0 * 32768.0, confrac = -32768.0 * 32768.0,
              cs_min = -32768.0 * 32768.0;

// jules_physics_init_mod, the jules_soil part (idempotent).
inline void init_soil(const lfric::NamelistFile& nml) {
  l_dpsids_dsdz = nml.get_logical("jules_soil", "l_dpsids_dsdz");
  l_soil_sat_down = nml.get_logical("jules_soil", "l_soil_sat_down");
  l_vg_soil = nml.get_logical("jules_soil", "l_vg_soil");
  soilhc_method = 2;
  confrac = 0.3;
  cs_min = 1.0e-6;
  zsmc = 1.0;
  zst = 1.0;
}
}  // namespace lfric::physics::jules_soil_mod
