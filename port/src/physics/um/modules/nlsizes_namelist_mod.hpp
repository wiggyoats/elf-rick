// Mirror of nlsizes_namelist_mod (UM): bl_levels (from the blayer namelist).
#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics::nlsizes_namelist_mod {

inline int bl_levels = 0;
inline int tr_ukca = 0;  // number of UKCA tracers (um_ukca_init sets it)
inline int model_levels = 0;  // number_of_layers
inline constexpr int sm_levels = 4;  // set in jules_control_init_mod
// Single-column horizon dims for the per-column conv_ll kernel (it only touches (1,1,k)).
inline int row_length = 1;
inline int rows = 1;

inline void init_bl_levels(const lfric::NamelistFile& nml) { bl_levels = nml.get_int("blayer", "bl_levels"); }
inline void init_model_levels(const lfric::NamelistFile& nml) { model_levels = nml.get_int("extrusion", "number_of_layers"); }


// (added for conv_gr)
inline int n_cca_lev = 0;  // um_control_init_mod: n_cca_lev = number_of_layers
inline void init_n_cca_lev(const lfric::NamelistFile& nml) { n_cca_lev = nml.get_int("extrusion", "number_of_layers"); }

}  // namespace lfric::physics::nlsizes_namelist_mod
