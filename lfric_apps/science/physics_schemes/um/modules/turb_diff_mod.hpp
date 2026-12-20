// Mirror of turb_diff_mod (UM): the Smagorinsky sub-filter switches the boundary layer reads, with the
// assignments of um_physics_init_mod (smagorinsky, bl_scheme Kprof). Other options throw.
#pragma once

#include <stdexcept>
#include <string>

#include "infrastructure/namelist.hpp"
#include "science/physics_schemes/um/modules/mixing_config_mod.hpp"

namespace lfric::physics::turb_diff_mod {

constexpr int imdi = -32768;
constexpr double rmdi = -32768.0 * 32768.0;

inline bool l_subfilter_horiz = false;
inline bool l_subfilter_vert = false;
inline bool l_blend_isotropic = true;
inline int turb_startlev_vert = imdi, turb_endlev_vert = imdi;
inline double mix_factor = rmdi;

// um_physics_init: the smagorinsky block (the case sets blending_kprof='2d_smag'); bl_levels from the namelist.
inline void init(const lfric::NamelistFile& nml) {
  const int bl_levels = nml.get_int("blayer", "bl_levels");
  if (nml.get_logical("mixing", "smagorinsky", false)) {
    mixing_config_mod::init(nml);
    mix_factor = nml.get_real("mixing", "mix_factor");
    turb_startlev_vert = 2;
    turb_endlev_vert = bl_levels;
    if (nml.get_string("blayer", "bl_scheme") == "HoC") {
      // blending_hoc: 3d_smag sub-filter in both directions, 3dte_mk1 horizontal only (3D TKE)
      const std::string bh = nml.get_string("blayer", "blending_hoc");
      if (bh != "3d_smag" && bh != "3dte_mk1") throw std::runtime_error("turb_diff_mod: blending_hoc " + bh + " not ported");
      l_subfilter_horiz = true;
      l_subfilter_vert = bh == "3d_smag";
      return;
    }
    const std::string blk = nml.get_string("blayer", "blending_kprof", "");
    if (blk == "2d_smag") {
      l_subfilter_horiz = true;
      l_subfilter_vert = false;
    } else if (blk == "blend_smag_fa" || blk == "blend_1dbl_fa" || blk == "blend_cth_shcu_only") {
      l_subfilter_horiz = true;
      l_subfilter_vert = true;
    } else {
      throw std::runtime_error("turb_diff_mod: blending_kprof " + blk + " not ported");
    }
  } else {
    l_subfilter_horiz = false;
    l_subfilter_vert = false;
  }
}

}  // namespace lfric::physics::turb_diff_mod
