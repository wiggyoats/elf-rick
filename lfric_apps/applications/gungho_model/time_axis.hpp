// The time axes of lfric_xios_time_axis_mod that read a file's records (ancillaries and lateral boundary conditions): the
// Gregorian dates XIOS keeps, the window of records, its interpolation. Used by ancil_fill.cpp and lbc_file.cpp.
#pragma once

#include <string>
#include <vector>

namespace gungho_model::ancil {

struct Date {
  int year = 0, month = 1, day = 1;
  double sod = 0.0;  // seconds into the day
  double seconds() const;
};

Date date_from_seconds(double total);
// "2021-03-24 00:00:00" (the CF reference date or the namelist's calendar date)
Date parse_date(const std::string& s);
// read_time_data: the file's "time" variable as dates (units 'seconds', 'hours' or 'days' since a reference date)
std::vector<Date> read_time_data(const std::string& path);

struct Window {
  int rec1 = 0, rec2 = 0;  // zero-based records of the file
  double window_dt = 0.0, window_time = 0.0;
};

// An xios_duration of whole months or of seconds (the only kinds the time axes use)
struct Dur {
  int months = 0;
  double seconds = 0.0;
};

// xios_date + xios_duration: months move the month (the day stays), the rest is seconds
Date add(const Date& d, const Dur& u);
// output_freq of a file definition ("1mo", "1ts", "2h" ...): the update frequency of a time axis
Dur parse_frequency(const std::string& f, double dt);
// The output_freq of the file `file_id` in the case's iodef.xml (next to the configuration), with the file definitions
// it includes expanded in place: the last definition that sets one wins.
Dur file_update_frequency(const std::string& config_path, const std::string& file_id, double dt);

// One field a time axis fills: the store's field and the file's variable (dimensions (time, values, cells), or with
// values_first (values, time, cells))
struct AxisField {
  std::string field, variable;
  bool values_first = false;
  // the field has several values per dof and levels, ndata-first (the easy aerosol bands): the variable's dimensions are
  // (ndata, time, levels, cells) and a cell's values k * ndata + i
  bool ndata_first = false;
  // the file is on the aerosol mesh (coarse_ozone_ancil, coarse_aerosol_ancil): coarse_aerosol.hpp
  bool aerosol_mesh = false;
  // Read through XIOS (read_field_time_var): the window's records of the owned cells, [(slot * ncells + cell) * nk + k],
  // k the cell's value index in the field (level, data value, or level * ndata + data value)
  std::vector<double> window_values;
  int ncells = 0, nk = 0;
};

struct Axis {
  std::string name, path;  // e.g. "ozone_time" and the data file
  std::vector<AxisField> fields;
  Dur population, update;
  int window_size = 3, current_window = 1;
  std::vector<Date> time_data;
  std::vector<int> index_data;
  std::vector<int> window;  // the records the last read put into the field's window (index_data(1:window_size))
  Date next_update, next_population;
  bool populate_now = false;
  // initialise: the axis is yearly when the time field's axis_ref is monthly_climatology (a climatology of one year, whose
  // records move on by a year as the model passes them), else it is a time series of real dates (emiss_axis)
  bool yearly = true;
  // interp_flag: false takes the first record of the window as it is (the 'surf' analyses, whose window is one record)
  bool interpolating = true;
};

// seconds_from_date (lfric_xios_utils_mod), on the scale of Date::seconds: the date's own seconds, but for a date more than a year of the
// calendar before the time origin's, which XIOS and its workaround place by whole years of the date's length
double seconds_from_date(const Date& d, const Date& time_origin);
void shift_forward(Axis& a);
// setup (the dates of the next update and population) and align
void setup_axis(Axis& a, const Date& start, const Date& time_origin, const Dur& update);
// update_fields: read the window's records (the next window_size of index_data)
void read_window(Axis& a);
// The window of interpolation at the model date: the records of the two entries from current_window
Window window_of(const Axis& a, const Date& model_date, const Date& time_origin);
// interp_field_1d: dData = f2 - f1; gradient = dt_recip dData; gradient = window_time gradient; f1 + gradient
double interpolate(const Window& w, double f1, double f2);

}  // namespace gungho_model::ancil
