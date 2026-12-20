// module casim_parent_mod (casim_parent.f90)
#pragma once

namespace lfric::physics::casim::casim_parent_mod {

constexpr int parent_unset = 0;
constexpr int parent_kid = 1;
constexpr int parent_monc = 2;
constexpr int parent_um = 3;

inline int casim_parent = parent_unset;

}  // namespace lfric::physics::casim::casim_parent_mod
