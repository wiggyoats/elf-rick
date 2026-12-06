// sw_seg_limit_size and lw_seg_limit_size of tuning_segments_mod, as um_sizes_init_mod sets them for ncells
// columns (row_length = ncells): the namelist limit when configure_segments and row_length > 1, else row_length.
#pragma once

#include <stdexcept>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::tuning_segments_mod_soc {

inline int sw_seg_limit_size = -2147483647, lw_seg_limit_size = -2147483647;
inline int sw_inc_seg_limit_size = -2147483647, lw_inc_seg_limit_size = -2147483647;

inline void init(const lfric::NamelistFile& nml, int ncells) {
  const bool seg = nml.get_logical("physics", "configure_segments") && ncells > 1;
  auto size = [&](const char* key) {
    if (!seg) return ncells;
    const int v = nml.get_int("physics", key);
    if (v < 0) throw std::runtime_error(std::string("tuning_segments_mod: specified ") + key + " is negative");
    return v >= 1 ? v : ncells;
  };
  sw_seg_limit_size = size("sw_segment_limit");
  lw_seg_limit_size = size("lw_segment_limit");
  if (nml.raw("physics", "sw_inc_segment_limit")) sw_inc_seg_limit_size = size("sw_inc_segment_limit");
  if (nml.raw("physics", "lw_inc_segment_limit")) lw_inc_seg_limit_size = size("lw_inc_segment_limit");
}

}  // namespace lfric::physics::tuning_segments_mod_soc
