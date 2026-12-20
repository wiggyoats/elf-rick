// Mirror of sci_face_selector_support_mod (LFRic): face_from_face_selector.
#pragma once

#include <algorithm>
#include <cstdlib>

#include "support/fortran.hpp"

namespace lfric::physics::sci_face_selector_support_mod {

inline int face_from_face_selector(int idx, int face_selector_ew, int face_selector_ns) {
  const int ew_or_ns = (1 + fsign(1, std::abs(face_selector_ew) - idx)) / 2;
  return -1 + ew_or_ns * 2 * (idx - std::min(0, face_selector_ew)) +
         (1 - ew_or_ns) * (1 + 2 * (idx - std::abs(face_selector_ew) - std::min(0, face_selector_ns)));
}

}  // namespace lfric::physics::sci_face_selector_support_mod
