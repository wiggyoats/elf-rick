// ukca_day_of_week_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_day_of_week_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// day_of_week (ukca_day_of_week_mod.f90 lines 49-67)
int day_of_week(int i_day, int i_month, int i_year) {
  [[maybe_unused]] int a = uninit_value<int>();
  [[maybe_unused]] int y = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  int day_of_week = uninit_value<int>();
  a = (((14 - i_month)) / 12);
  y = (i_year - a);
  m = ((i_month + (12 * a)) - 2);
  day_of_week = ((((((((i_day + y) + (y / 4)) - (y / 100)) + (y / 400)) + (((31 * m)) / 12))) % 7) + 1);
  return day_of_week;
}

}  // namespace lfric::physics::uk
