// shell_sort (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/shell_sort.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// shell_sort (shell_sort.f90 lines 28-92)
void shell_sort(int n, int* pointer_p, double* key_p) {
  Fa<int, 1> pointer(pointer_p, 1, n);
  Fa<double, 1> key(key_p, 1, n);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SHELL_SORT";
  [[maybe_unused]] int gap = uninit_value<int>();
  [[maybe_unused]] int pointer_temp = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((n == 1)) {
    pointer(1) = 1;
    return;
  }
  gap = n;
  { while ((gap >= 2)) {
    gap = (gap / 2);
    { const int _e1 = (n - 1);
    for (j = gap; j <= _e1; ++j) {
      { const int _e2 = 1; const int _s3 = (-gap);
      for (k = ((j - gap) + 1); _s3 > 0 ? k <= _e2 : k >= _e2; k += _s3) {
        if ((key(pointer(k)) > key(pointer((k + gap))))) {
          pointer_temp = pointer(k);
          pointer(k) = pointer((k + gap));
          pointer((k + gap)) = pointer_temp;
        }
      } }
    } }
  } }
}

}  // namespace lfric::physics
