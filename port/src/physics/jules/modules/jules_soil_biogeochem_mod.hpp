// Mirror of jules_soil_biogeochem_mod (JULES): module defaults. LFRic does not read &jules_soil_biogeochem,
// so q10_soil, kaps, tau_resp, fsthsat_cs_decomp_opt1 and kaps_4pool stay at rmdi.
#pragma once

namespace lfric::physics::jules_soil_biogeochem_mod {

constexpr int soil_model_1pool = 1, soil_model_4pool = 2, soil_model_ecosse = 3;
constexpr double rmdi = -32768.0 * 32768.0;

inline int soil_bgc_model = soil_model_1pool;
inline double q10_soil = rmdi, kaps = rmdi, tau_resp = rmdi, fsthsat_cs_decomp_opt1 = rmdi;
inline double kaps_4pool[4] = {rmdi, rmdi, rmdi, rmdi};
inline bool l_layeredC = false, l_q10 = true, l_soil_resp_lev2 = false;
inline int cs_decomp_soil_moist_func = 0;
// ---- added for soil_htc (HYD_B) ----
inline bool l_bgc_heat = false;  // module default .FALSE.
inline double heat_of_respiration = rmdi;

}  // namespace lfric::physics::jules_soil_biogeochem_mod
