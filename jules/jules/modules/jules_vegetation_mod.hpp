// Mirror of jules_vegetation_mod (JULES): the items used by sparm (can_model, l_spec_veg_z0, l_vegdrag_pft).
#pragma once

#include <stdexcept>
#include <string>
#include <vector>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::jules_vegetation_mod {

inline int can_model = 4;                 // module default, not set by LFRic
inline bool l_spec_veg_z0 = false;
inline std::vector<bool> l_vegdrag_pft;   // npft_max .false. (not set by LFRic)

// ---- added for physiol / sf_stom (JULES vegetation physiology) ----
constexpr int photo_collatz = 1, photo_farquhar = 2, photo_sox_collatz = 3;
constexpr int stomata_jacobs = 1, stomata_medlyn = 2, stomata_sox = 3;
constexpr int imdi_veg = -32768;
// Module defaults; LFRic sets can_rad_mod, ilayers, photo_model, stomata_model and the l_* below from the namelist.
inline int can_rad_mod = 4, ilayers = imdi_veg, photo_model = imdi_veg, stomata_model = imdi_veg;
inline int fsmc_shape = 0;
inline bool l_bvoc_emis = false, l_o3_damage = false, l_sugar = false, l_use_pft_psi = false, l_limit_canhc = false,
            l_inferno = false, l_trif_fire = false;
// Not set by LFRic (module defaults, .false.)
inline bool l_crop = false, l_triffid = false, l_trait_phys = false, l_stem_resp_fix = false,
            l_scale_resp_pm = false, l_leaf_n_resp_fix = false, l_fapar_diag = false, l_red = false,
            l_phenol = false;

// jules_physics_init_mod: l_spec_veg_z0 from the jules_vegetation namelist (idempotent).
inline void init(const lfric::NamelistFile& nml) {
  l_spec_veg_z0 = nml.get_logical("jules_vegetation", "l_spec_veg_z0", false);
  l_vegdrag_pft.assign(100, false);
  // physiol / sf_stom items (jules_physics_init_mod, jules_vegetation part)
  // Items absent from the namelist keep their module defaults (as with the Fortran config reader's defaults)
  if (nml.raw("jules_vegetation", "can_rad_mod")) {
    const std::string v = nml.get_string("jules_vegetation", "can_rad_mod");
    if (v == "one") can_rad_mod = 1;
    else if (v == "four") can_rad_mod = 4;
    else if (v == "five") can_rad_mod = 5;
    else if (v == "six") can_rad_mod = 6;
    else throw std::runtime_error("jules_vegetation_mod: can_rad_mod " + v + " not ported");
  }
  ilayers = 10;
  l_bvoc_emis = nml.get_logical("jules_vegetation", "l_bvoc_emis", false);
  l_inferno = nml.get_logical("jules_vegetation", "l_inferno", false);
  l_limit_canhc = nml.get_logical("jules_vegetation", "l_limit_canhc", false);
  l_o3_damage = nml.get_logical("jules_vegetation", "l_o3_damage", false);
  l_sugar = nml.get_logical("jules_vegetation", "l_sugar", false);
  l_trif_fire = nml.get_logical("jules_vegetation", "l_trif_fire", false);
  l_use_pft_psi = nml.get_logical("jules_vegetation", "l_use_pft_psi", false);
  if (nml.raw("jules_vegetation", "photo_model")) {
    const std::string v = nml.get_string("jules_vegetation", "photo_model");
    if (v == "collatz") photo_model = photo_collatz;
    else if (v == "farquhar") photo_model = photo_farquhar;
    else throw std::runtime_error("jules_vegetation_mod: photo_model " + v + " not ported");
  }
  if (nml.raw("jules_vegetation", "stomata_model")) {
    const std::string v = nml.get_string("jules_vegetation", "stomata_model");
    if (v == "jacobs") stomata_model = stomata_jacobs;
    else if (v == "medlyn") stomata_model = stomata_medlyn;
    else throw std::runtime_error("jules_vegetation_mod: stomata_model " + v + " not ported");
  }
}

}  // namespace lfric::physics::jules_vegetation_mod

// ---- added for hydrol (HYD_A) ----
namespace lfric::physics::jules_vegetation_mod {
inline bool l_nitrogen = false;  // module default, not set by LFRic
}  // namespace lfric::physics::jules_vegetation_mod
