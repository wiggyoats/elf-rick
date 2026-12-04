// Mirror of errormessagelength_mod (UM): errormessagelength = 2 * filenamelength (filenamelength_mod: 256).
#pragma once

namespace lfric::physics::errormessagelength_mod {

constexpr int filenamelength = 256;
constexpr int errormessagelength = 2 * filenamelength;

}  // namespace lfric::physics::errormessagelength_mod
