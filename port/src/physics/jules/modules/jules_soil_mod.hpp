// Mirror of jules_soil_mod (JULES): dzsoil (set in jules_physics_init_mod, sm_levels = 4).
#pragma once

namespace lfric::physics::jules_soil_mod {

inline constexpr int sm_levels = 4;
inline double dzsoil[sm_levels] = {0.1, 0.25, 0.65, 2.0};
// heat_con: soilhc_method = 2 (jules_physics_init_mod); thermal conductivities of air, ice, water (W/m/K)
inline int soilhc_method = 2;
constexpr double hcair = 0.025, hcice = 2.24, hcwat = 0.56;

}  // namespace lfric::physics::jules_soil_mod
