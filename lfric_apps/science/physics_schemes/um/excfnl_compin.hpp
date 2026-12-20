// excfnl_compin (UM boundary_layer/excfnl_compin.f90): compresses the inner to-do list (j = 1 only).
#pragma once

#include <stdexcept>

#include "physics/um/farray.hpp"

namespace lfric::physics {

inline void excfnl_compin(V1<int> up, V1<double> wb_ratio, V1<double> dec_thres, int sw, int& c_len_i,
                          V1<int> ind_todo_i, V1<int> todo_inner) {
  if (sw == 1) {
    for (int n = 1; n <= c_len_i; ++n) {
      const int l = ind_todo_i(n);
      const int i1 = l;
      todo_inner(n) = ((up(l) == 1 && wb_ratio(i1) < dec_thres(i1)) || (up(l) == 0 && wb_ratio(i1) > dec_thres(i1))) ? 1 : 0;
    }
  } else if (sw == 2) {
    for (int n = 1; n <= c_len_i; ++n) {
      const int l = ind_todo_i(n);
      const int i1 = l;
      todo_inner(n) = ((up(l) == 1 && wb_ratio(i1) > dec_thres(i1)) || (up(l) == 0 && wb_ratio(i1) < dec_thres(i1))) ? 1 : 0;
    }
  }
  int m = 0;
  for (int n = 1; n <= c_len_i; ++n) {
    if (todo_inner(n)) {
      m = m + 1;
      todo_inner(m) = todo_inner(n);
      ind_todo_i(m) = ind_todo_i(n);
    }
  }
  c_len_i = m;
}

}  // namespace lfric::physics
