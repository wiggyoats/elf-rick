// ukca_time_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_time_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_time_mod.hpp"

namespace lfric::physics::uk {

// set_time (ukca_time_mod.f90 lines 63-85)
void set_time(int* time_data_p) {
  using ukca_time_mod::i_year;
  using ukca_time_mod::i_month;
  using ukca_time_mod::i_day;
  using ukca_time_mod::i_hour;
  using ukca_time_mod::i_minute;
  using ukca_time_mod::i_second;
  using ukca_time_mod::i_day_number;
  V1<int> time_data{time_data_p, 1};
  i_year = time_data(1);
  i_month = time_data(2);
  i_day = time_data(3);
  i_hour = time_data(4);
  i_minute = time_data(5);
  i_second = time_data(6);
  i_day_number = time_data(7);
  return;
}

// set_previous_time (ukca_time_mod.f90 lines 89-109)
void set_previous_time(int* time_data_p) {
  using ukca_time_mod::i_year_previous;
  using ukca_time_mod::i_hour_previous;
  using ukca_time_mod::i_minute_previous;
  using ukca_time_mod::i_second_previous;
  using ukca_time_mod::i_day_number_previous;
  V1<int> time_data{time_data_p, 1};
  i_year_previous = time_data(1);
  i_hour_previous = time_data(4);
  i_minute_previous = time_data(5);
  i_second_previous = time_data(6);
  i_day_number_previous = time_data(7);
  return;
}

}  // namespace lfric::physics::uk
