// copy_config_value (photol_setup_mod.f90 generic interface): allocates the destination and copies the source array.
#pragma once

namespace lfric::physics::uk {

template <class T>
inline void copy_config_value(const T* src, T& dst) {
  if (src != nullptr) dst = *src;
}

}  // namespace lfric::physics::uk
