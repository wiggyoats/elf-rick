// Bridge to um_physics_init_mod's RADAER mode counts (set by um_physics_init_mod::init in the SOCRATES mirror).
#pragma once

#include "interfaces/socrates_interface/modules/um_physics_init_mod.hpp"

namespace lfric::physics::uk::um_physics_init_mod {

inline int& n_radaer_mode = ::lfric::physics::um_physics_init_mod::n_radaer_mode;
inline int& n_aer_mode_sw = ::lfric::physics::um_physics_init_mod::n_aer_mode_sw;
inline int& n_aer_mode_lw = ::lfric::physics::um_physics_init_mod::n_aer_mode_lw;

}  // namespace lfric::physics::uk::um_physics_init_mod
