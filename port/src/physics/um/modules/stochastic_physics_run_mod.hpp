// Mirror of stochastic_physics_run_mod (UM): the random-parameter items the large-scale
// precipitation reads. LFRic does not use random parameters here (l_rp2 = .false.).
#pragma once

namespace lfric::physics::stochastic_physics_run_mod {

inline bool l_rp2 = false;
inline int i_rp_scheme = -32768;  // imdi: um_physics_init sets 1 (RP2b) only with random parameters
inline constexpr int i_rp2b = 1;
inline int rp_idx = 2;  // stochastic_physics_run_mod: rp_idx = 2 (rp_min_idx = 1)
inline double m_ci_rp[3] = {-1073741824.0, -1073741824.0, -1073741824.0};  // rmdi (n_rp = 3)

}  // namespace lfric::physics::stochastic_physics_run_mod
