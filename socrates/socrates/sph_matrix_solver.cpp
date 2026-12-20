// sph_matrix_solver (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/sph_matrix_solver.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// sph_matrix_solver (sph_matrix_solver.f90 lines 33-289)
void sph_matrix_solver(int n_matrix, int n_step, int n_block, double* a_p, double* b_p, double* x_p, int nd_matrix, int nd_equation, int nd_diagonal) {
  Fa<double, 3> a(a_p, 1, nd_matrix, 1, nd_equation, 1, nd_diagonal);
  Fa<double, 2> b(b_p, 1, nd_matrix, 1, nd_equation);
  Fa<double, 2> x(x_p, 1, nd_matrix, 1, nd_equation);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SPH_MATRIX_SOLVER";
  [[maybe_unused]] int i_step = uninit_value<int>();
  [[maybe_unused]] int i_phase = uninit_value<int>();
  [[maybe_unused]] int ie = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int right = uninit_value<int>();
  [[maybe_unused]] int row_first = uninit_value<int>();
  [[maybe_unused]] int row_last = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> i_pivot; i_pivot.allocate(1, nd_matrix);
  [[maybe_unused]] Fal<int, 1> offset_pivot; offset_pivot.allocate(1, nd_matrix);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] Fal<double, 1> pivot; pivot.allocate(1, nd_matrix);
  [[maybe_unused]] Fal<double, 1> rho; rho.allocate(1, nd_matrix);
  [[maybe_unused]] double aabs = uninit_value<double>();
  [[maybe_unused]] double tmp = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  i_step = 1;
  { while ((i_step <= n_step)) {
    { const int _e1 = 2;
    for (i_phase = 1; i_phase <= _e1; ++i_phase) {
      { const int _e2 = n_block;
      for (i = 1; i <= _e2; ++i) {
        ie = ((n_block * ((((2 * i_step) + i_phase) - 3))) + i);
        ic = ((n_block * ((3 - i_phase))) + i);
        if ((i_step < n_step)) {
          right = (n_block * ((8 - (2 * i_phase))));
        } else {
          right = (n_block * ((6 - (2 * i_phase))));
        }
        { const int _e3 = n_matrix;
        for (l = 1; l <= _e3; ++l) {
          pivot(l) = std::abs(a(l, ie, ic));
          i_pivot(l) = ie;
          offset_pivot(l) = 0;
        } }
        { const int _e4 = std::min<int>(((ie + (n_block * i_phase)) - i), ((2 * n_step) * n_block));
        for (j = (ie + 1); j <= _e4; ++j) {
          { const int _e5 = n_matrix;
          for (l = 1; l <= _e5; ++l) {
            aabs = std::abs(a(l, j, ic));
            if ((aabs > pivot(l))) {
              pivot(l) = aabs;
              i_pivot(l) = j;
            }
          } }
        } }
        if ((i_phase == 1)) {
          { const int _e6 = (n_block * (std::min<int>(((2 * i_step) + 1), (2 * n_step))));
          for (j = ((n_block * (((2 * i_step) - 1))) + 1); j <= _e6; ++j) {
            { const int _e7 = n_matrix;
            for (l = 1; l <= _e7; ++l) {
              aabs = std::abs(a(l, j, (ic - (2 * n_block))));
              if ((aabs > pivot(l))) {
                pivot(l) = aabs;
                i_pivot(l) = j;
                offset_pivot(l) = (2 * n_block);
              }
            } }
          } }
        }
        { const int _e8 = right;
        for (j = ic; j <= _e8; ++j) {
          { const int _e9 = n_matrix;
          for (l = 1; l <= _e9; ++l) {
            tmp = a(l, ie, j);
            a(l, ie, j) = a(l, i_pivot(l), (j - offset_pivot(l)));
            a(l, i_pivot(l), (j - offset_pivot(l))) = tmp;
          } }
        } }
        { const int _e10 = n_matrix;
        for (l = 1; l <= _e10; ++l) {
          tmp = b(l, ie);
          b(l, ie) = b(l, i_pivot(l));
          b(l, i_pivot(l)) = tmp;
        } }
        row_first = (ie + 1);
        if ((i_step < n_step)) {
          row_last = ((ie + (n_block * i_phase)) - i);
        } else {
          row_last = ((ie + n_block) - i);
        }
        { const int _e11 = row_last;
        for (j = row_first; j <= _e11; ++j) {
          { const int _e12 = n_matrix;
          for (l = 1; l <= _e12; ++l) {
            rho(l) = (a(l, j, ic) / a(l, ie, ic));
            b(l, j) = (b(l, j) - (rho(l) * b(l, ie)));
          } }
          { const int _e13 = right;
          for (k = (ic + 1); k <= _e13; ++k) {
            { const int _e14 = n_matrix;
            for (l = 1; l <= _e14; ++l) {
              a(l, j, k) = (a(l, j, k) - (rho(l) * a(l, ie, k)));
            } }
          } }
        } }
        if ((i_phase == 1)) {
          row_first = ((n_block * (((2 * i_step) - 1))) + 1);
          if ((i_step < n_step)) {
            row_last = (n_block * (((2 * i_step) + 1)));
          } else {
            row_last = ((n_block * 2) * i_step);
          }
          { const int _e15 = row_last;
          for (j = row_first; j <= _e15; ++j) {
            { const int _e16 = n_matrix;
            for (l = 1; l <= _e16; ++l) {
              rho(l) = (a(l, j, (ic - (2 * n_block))) / a(l, ie, ic));
              b(l, j) = (b(l, j) - (rho(l) * b(l, ie)));
            } }
            { const int _e17 = right;
            for (k = (ic + 1); k <= _e17; ++k) {
              { const int _e18 = n_matrix;
              for (l = 1; l <= _e18; ++l) {
                a(l, j, (k - (2 * n_block))) = (a(l, j, (k - (2 * n_block))) - (rho(l) * a(l, ie, k)));
              } }
            } }
          } }
        }
      } }
    } }
    i_step = (i_step + 1);
  } }
  i_step = n_step;
  { while ((i_step >= 1)) {
    { const int _e19 = 1; const int _s20 = (-1);
    for (i_phase = 2; _s20 > 0 ? i_phase <= _e19 : i_phase >= _e19; i_phase += _s20) {
      if ((i_step < n_step)) {
        right = (n_block * ((8 - (2 * i_phase))));
      } else {
        right = (n_block * ((6 - (2 * i_phase))));
      }
      { const int _e21 = 1; const int _s22 = (-1);
      for (i = n_block; _s22 > 0 ? i <= _e21 : i >= _e21; i += _s22) {
        ie = ((n_block * ((((2 * i_step) + i_phase) - 3))) + i);
        ic = ((((3 - i_phase)) * n_block) + i);
        { const int _e23 = n_matrix;
        for (l = 1; l <= _e23; ++l) {
          x(l, ie) = b(l, ie);
        } }
        { const int _e24 = (right - ic);
        for (j = 1; j <= _e24; ++j) {
          { const int _e25 = n_matrix;
          for (l = 1; l <= _e25; ++l) {
            x(l, ie) = (x(l, ie) - (a(l, ie, (j + ic)) * x(l, (ie + j))));
          } }
        } }
        { const int _e26 = n_matrix;
        for (l = 1; l <= _e26; ++l) {
          x(l, ie) = (x(l, ie) / a(l, ie, ic));
        } }
      } }
    } }
    i_step = (i_step - 1);
  } }
}

}  // namespace lfric::physics
