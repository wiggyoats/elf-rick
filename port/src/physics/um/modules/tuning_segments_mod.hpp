// Mirror of tuning_segments_mod (UM): bl_segment_size, as set by um_sizes_init.
#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics::tuning_segments_mod {

inline int bl_segment_size = -2147483647;

// um_sizes_init: bl_segment from the physics namelist if positive, else row_length.
inline void init(const lfric::NamelistFile& nml, int row_length) {
  const int bl_segment = nml.get_int("physics", "bl_segment");
  bl_segment_size = bl_segment >= 1 ? bl_segment : row_length;
}

}  // namespace lfric::physics::tuning_segments_mod
