// Mirror of tuning_segments_mod (UM): precip_segment_size, as set by um_sizes_init_mod for a kernel
// that is passed ncells columns (row_length = ncells).
#pragma once

#include <stdexcept>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::tuning_segments_mod {

inline int precip_segment_size = 1;

// um_sizes_init(ncells): configure_segments .and. row_length > 1 selects ls_ppn_segment, else row_length.
inline void init_precip_segment_size(const lfric::NamelistFile& nml, int ncells) {
  const bool configure_segments = nml.get_logical("physics", "configure_segments");
  if (configure_segments && ncells > 1) {
    const int s = nml.get_int("physics", "ls_ppn_segment");
    if (s < 0) throw std::runtime_error("tuning_segments_mod: ls_ppn_segment is negative");
    precip_segment_size = s >= 1 ? s : ncells;
  } else {
    precip_segment_size = ncells;
  }
}


// (added for conv_gr)
inline int conv_gr_segment_size = -32768;  // imdi

// um_sizes_init(ncells): conv_gr_segment (configure_segments and row_length > 1), else row_length.
inline void init_conv_gr_segment(const lfric::NamelistFile& nml, int row_length) {
  const int conv_gr_segment = nml.get_int("physics", "conv_gr_segment");
  if (nml.get_logical("physics", "configure_segments") && row_length > 1) {
    if (conv_gr_segment < 0) throw std::runtime_error("tuning_segments_mod: specified gr_convection segment is -ve");
    conv_gr_segment_size = conv_gr_segment >= 1 ? conv_gr_segment : row_length;
  } else {
    conv_gr_segment_size = row_length;
  }
}


// bl_segment_size (um_sizes_init(ncells): configure_segments .and. row_length > 1 selects bl_segment, else row_length)
inline int bl_segment_size = -32768;  // imdi
inline void init_bl_segment_size(const lfric::NamelistFile& nml, int ncells) {
  const bool configure_segments = nml.get_logical("physics", "configure_segments");
  if (configure_segments && ncells > 1) {
    const int s = nml.get_int("physics", "bl_segment");
    if (s < 0) throw std::runtime_error("tuning_segments_mod: bl_segment is negative");
    bl_segment_size = s >= 1 ? s : ncells;
  } else {
    bl_segment_size = ncells;
  }
}

// (added for the USSP spectral gravity-wave drag) um_sizes_init: ussp_segment when configure_segments and
// row_length > 1, else row_length. Not read by the single-segment port of gw_ussp.
inline int ussp_seg_size = -32768;

}  // namespace lfric::physics::tuning_segments_mod
