// Mirror of jules_irrig_mod (JULES): the irrigation switches used by physiol. LFRic never sets them
// (module defaults .FALSE.), so irrigation is off; irrig_tile (c_irrigation) is imdi (irrig_option /= 2).
#pragma once

namespace lfric::physics::jules_irrig_mod {

constexpr bool l_irrig_dmd = false, l_soil_evap_irrig_separate = false;
constexpr int irrig_tile_value = -32768;  // irrig_tile(:) = imdi

}  // namespace lfric::physics::jules_irrig_mod
