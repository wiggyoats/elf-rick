// quicksort (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/quicksort.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"

namespace lfric::physics {

// quicksort (quicksort.f90 lines 30-204)
void quicksort(int n_elem, double* a_array_p, double* b_array_p) {
  using rad_pcf::i_normal;
  using rad_pcf::i_err_fatal;
  using errormessagelength_mod::errormessagelength;
  Fa<double, 1> a_array(a_array_p, 1, n_elem);
  Fa<double, 1> b_array(b_array_p, 1, n_elem);
  constexpr int n_elem_isort = 7;
  constexpr int n_elem_stack = 50;
  const std::string routinename = "QUICKSORT";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ir = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int j_stack = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> i_stack; i_stack.allocate(1, n_elem_stack);
  [[maybe_unused]] double a_elem = uninit_value<double>();
  [[maybe_unused]] double b_elem = uninit_value<double>();
  [[maybe_unused]] double temp_elem = uninit_value<double>();
  static int ierr = i_normal;
  std::string cmessage(errormessagelength, ' ');
  j_stack = 0;
  l = 1;
  ir = n_elem;
  { for (;;) {
    if (((ir - l) < n_elem_isort)) {
      { const int _e1 = ir;
      for (j = (l + 1); j <= _e1; ++j) {
        a_elem = a_array(j);
        b_elem = b_array(j);
        i = (j - 1);
        { while (((i >= l) && (a_array(i) > a_elem))) {
          a_array((i + 1)) = a_array(i);
          b_array((i + 1)) = b_array(i);
          i = (i - 1);
        } }
        a_array((i + 1)) = a_elem;
        b_array((i + 1)) = b_elem;
      } }
      if ((j_stack == 0)) goto outer_loop_exit;
      ir = i_stack(j_stack);
      l = i_stack((j_stack - 1));
      j_stack = (j_stack - 2);
    } else {
      k = (((l + ir)) / 2);
      temp_elem = a_array(k);
      a_array(k) = a_array((l + 1));
      a_array((l + 1)) = temp_elem;
      temp_elem = b_array(k);
      b_array(k) = b_array((l + 1));
      b_array((l + 1)) = temp_elem;
      if ((a_array(l) > a_array(ir))) {
        temp_elem = a_array(l);
        a_array(l) = a_array(ir);
        a_array(ir) = temp_elem;
        temp_elem = b_array(l);
        b_array(l) = b_array(ir);
        b_array(ir) = temp_elem;
      }
      if ((a_array((l + 1)) > a_array(ir))) {
        temp_elem = a_array((l + 1));
        a_array((l + 1)) = a_array(ir);
        a_array(ir) = temp_elem;
        temp_elem = b_array((l + 1));
        b_array((l + 1)) = b_array(ir);
        b_array(ir) = temp_elem;
      }
      if ((a_array(l) > a_array((l + 1)))) {
        temp_elem = a_array(l);
        a_array(l) = a_array((l + 1));
        a_array((l + 1)) = temp_elem;
        temp_elem = b_array(l);
        b_array(l) = b_array((l + 1));
        b_array((l + 1)) = temp_elem;
      }
      i = (l + 1);
      j = ir;
      a_elem = a_array((l + 1));
      b_elem = b_array((l + 1));
      { for (;;) {
        i = (i + 1);
        { while ((a_array(i) < a_elem)) {
          i = (i + 1);
        } }
        j = (j - 1);
        { while ((a_array(j) > a_elem)) {
          j = (j - 1);
        } }
        if ((j < i)) goto inner_loop_exit;
        temp_elem = a_array(i);
        a_array(i) = a_array(j);
        a_array(j) = temp_elem;
        temp_elem = b_array(i);
        b_array(i) = b_array(j);
        b_array(j) = temp_elem;
      } }
      inner_loop_exit:;
      a_array((l + 1)) = a_array(j);
      a_array(j) = a_elem;
      b_array((l + 1)) = b_array(j);
      b_array(j) = b_elem;
      j_stack = (j_stack + 2);
      if ((j_stack > n_elem_stack)) {
        ierr = i_err_fatal;
        goto outer_loop_exit;
      }
      if ((((ir - i) + 1) >= (j - l))) {
        i_stack(j_stack) = ir;
        i_stack((j_stack - 1)) = i;
        ir = (j - 1);
      } else {
        i_stack(j_stack) = (j - 1);
        i_stack((j_stack - 1)) = l;
        l = i;
      }
    }
  } }
  outer_loop_exit:;
  if ((ierr != i_normal)) {
    throw std::runtime_error("quicksort: error exit (ereport): " + ftrim(cmessage));
  }
}

}  // namespace lfric::physics
