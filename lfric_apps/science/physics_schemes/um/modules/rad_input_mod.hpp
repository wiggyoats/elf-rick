// Mirror of rad_input_mod (radiation_control): only two_d_fsd_factor so far,
// set in um_physics_init_mod from the cloud namelist.
#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics::rad_input_mod {

inline double two_d_fsd_factor = -1073741824.0;  // rmdi
extern double co2_mmr;  // rmdi; set by the JULES kernels from co2_mix_ratio_now (host_module_variables.cpp)

inline void init(const lfric::NamelistFile& nml) { two_d_fsd_factor = nml.get_real("cloud", "two_d_fsd_factor"); }


// (added for conv_gr)
inline bool l_cca_md_prog = false;  // set only for i_fsd = regime cases (radiation control, not run here)
inline bool l_cca_sh_prog = false;

}  // namespace lfric::physics::rad_input_mod
