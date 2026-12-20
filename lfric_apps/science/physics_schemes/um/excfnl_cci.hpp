// excfnl_cci (UM boundary_layer/excfnl_cci.f90): compresses the to-do list.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

inline void excfnl_cci(int& c_len, V1<int> to_do, V1<int> ind_todo) {
  int m = 0;
  for (int n = 1; n <= c_len; ++n) {
    if (to_do(n)) {
      m = m + 1;
      to_do(m) = to_do(n);
      ind_todo(m) = ind_todo(n);
    }
  }
  c_len = m;
}

}  // namespace lfric::physics
