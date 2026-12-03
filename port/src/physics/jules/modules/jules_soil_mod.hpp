// Mirror of jules_soil_mod (JULES): dzsoil (set in jules_physics_init_mod, sm_levels = 4).
#pragma once

namespace lfric::physics::jules_soil_mod {

inline constexpr int sm_levels = 4;
inline double dzsoil[sm_levels] = {0.1, 0.25, 0.65, 2.0};

}  // namespace lfric::physics::jules_soil_mod
