// The time axes of lfric_xios_time_axis_mod: see time_axis.hpp.
#include "applications/gungho_model/time_axis.hpp"

#include <netcdf.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <regex>
#include <sstream>
#include <stdexcept>

#include "infrastructure/log.hpp"

namespace gungho_model::ancil {

using lfric::log_event;

// ---------------------------------------------------------------------------------------------------------------
// Dates: the Gregorian calendar XIOS keeps, as seconds (the differences seconds_from_date takes)

static long long days_from_civil(long long y, int m, int d) {
  y -= m <= 2;
  const long long era = (y >= 0 ? y : y - 399) / 400;
  const long long yoe = y - era * 400;
  const long long doy = (153 * (m + (m > 2 ? -3 : 9)) + 2) / 5 + d - 1;
  const long long doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
  return era * 146097 + doe - 719468;
}

static void civil_from_days(long long z, int& y, int& m, int& d) {
  z += 719468;
  const long long era = (z >= 0 ? z : z - 146096) / 146097;
  const long long doe = z - era * 146097;
  const long long yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
  const long long yy = yoe + era * 400;
  const long long doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
  const long long mp = (5 * doy + 2) / 153;
  d = static_cast<int>(doy - (153 * mp + 2) / 5 + 1);
  m = static_cast<int>(mp < 10 ? mp + 3 : mp - 9);
  y = static_cast<int>(yy + (m <= 2));
}


double Date::seconds() const { return static_cast<double>(days_from_civil(year, month, day)) * 86400.0 + sod; }

Date date_from_seconds(const double total) {
  const long long days = static_cast<long long>(std::floor(total / 86400.0));
  Date d;
  civil_from_days(days, d.year, d.month, d.day);
  d.sod = total - static_cast<double>(days) * 86400.0;
  return d;
}

// "2021-03-24 00:00:00" (the CF reference date or the namelist's calendar date)
Date parse_date(const std::string& s) {
  int y = 0, mo = 0, d = 0, h = 0, mi = 0, sec = 0;
  if (std::sscanf(s.c_str(), "%d-%d-%d %d:%d:%d", &y, &mo, &d, &h, &mi, &sec) < 3)
    throw std::runtime_error("ancillary: cannot read the date '" + s + "'");
  Date r;
  r.year = y;
  r.month = mo;
  r.day = d;
  r.sod = h * 3600.0 + mi * 60.0 + sec;
  return r;
}

static void check(const int status, const std::string& what) {
  if (status != NC_NOERR) throw std::runtime_error("ancillary: NetCDF error (" + what + "): " + nc_strerror(status));
}

// read_time_data: the file's "time" variable as dates (units 'seconds', 'hours' or 'days' since a reference date)
std::vector<Date> read_time_data(const std::string& path) {
  int ncid = 0, varid = 0, dimid = 0;
  check(nc_open(path.c_str(), NC_NOWRITE, &ncid), "open " + path);
  if (nc_inq_varid(ncid, "time", &varid) != NC_NOERR)
    throw std::runtime_error("ancillary: " + path + " has no time variable (a month_number axis is not ported)");
  std::size_t len = 0;
  check(nc_inq_vardimid(ncid, varid, &dimid), "time dimension");
  check(nc_inq_dimlen(ncid, dimid, &len), "time length");
  std::vector<double> values(len);
  check(nc_get_var_double(ncid, varid, values.data()), "time");
  std::size_t alen = 0;
  check(nc_inq_attlen(ncid, varid, "units", &alen), "time units");
  std::string units(alen, '\0');
  check(nc_get_att_text(ncid, varid, "units", units.data()), "time units");
  check(nc_close(ncid), "close");
  const std::size_t since = units.find(" since ");
  if (since == std::string::npos) throw std::runtime_error("ancillary: odd time units '" + units + "' in " + path);
  const std::string unit = units.substr(0, since);
  double unit_seconds = 0.0;
  if (unit == "seconds") unit_seconds = 1.0;
  else if (unit == "hours") unit_seconds = 3600.0;
  else if (unit == "days") unit_seconds = 86400.0;
  else throw std::runtime_error("ancillary: time units '" + unit + "' of " + path + " are not ported");
  const double ref = parse_date(units.substr(since + 7)).seconds();
  std::vector<Date> dates;
  for (const double v : values) dates.push_back(date_from_seconds(ref + v * unit_seconds));
  return dates;
}

// ---------------------------------------------------------------------------------------------------------------
// A time axis (lfric_xios_time_axis_mod) that is yearly and interpolating: its state (the file's records rotated and
// their years shifted, the window of records read, when it next populates and updates), the XIOS date arithmetic it
// needs, and its steps. align() rotates the records until the first is at or before the model date and the second after it.

// An xios_duration of whole months or of seconds (the only kinds the time axes use)

// xios_date + xios_duration: months move the month (the day stays), the rest is seconds
Date add(const Date& d, const Dur& u) {
  Date r = d;
  if (u.months != 0) {
    const int m = r.month - 1 + u.months;
    r.year += (m >= 0 ? m / 12 : -((11 - m) / 12));
    r.month = ((m % 12) + 12) % 12 + 1;
  }
  if (u.seconds != 0.0) r = date_from_seconds(r.seconds() + u.seconds);
  return r;
}

// output_freq of a file definition ("1mo", "1ts", "2h" ...): the update frequency of a time axis
Dur parse_frequency(const std::string& f, const double dt) {
  std::size_t used = 0;
  const double n = std::stod(f, &used);
  const std::string unit = f.substr(used);
  Dur u;
  if (unit == "mo") u.months = static_cast<int>(n);
  else if (unit == "y") u.months = static_cast<int>(n) * 12;
  else if (unit == "ts") u.seconds = n * dt;
  else if (unit == "d") u.seconds = n * 86400.0;
  else if (unit == "h") u.seconds = n * 3600.0;
  else if (unit == "mi") u.seconds = n * 60.0;
  else if (unit == "s") u.seconds = n;
  else throw std::runtime_error("ancillary: output_freq '" + f + "' is not ported");
  return u;
}

// The output_freq of the file `file_id` in the case's iodef.xml (next to the configuration), with the file definitions
// it includes expanded in place: the last definition that sets one wins.
Dur file_update_frequency(const std::string& config_path, const std::string& file_id, const double dt) {
  const auto slash = config_path.find_last_of('/');
  const std::string dir = slash == std::string::npos ? "" : config_path.substr(0, slash + 1);
  const auto slurp = [](const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("ancillary: cannot read " + path);
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
  };
  std::string text = slurp(dir + "iodef.xml");
  static const std::regex include_re(R"re(<file_definition\s+src="([^"]+)"\s*/>)re");
  std::string expanded;
  auto last = text.cbegin();
  for (std::sregex_iterator it(text.begin(), text.end(), include_re), end; it != end; ++it) {
    expanded.append(last, text.cbegin() + it->position());
    expanded += slurp(dir + (*it)[1].str());
    last = text.cbegin() + it->position() + it->length();
  }
  expanded.append(last, text.cend());
  static const std::regex file_re(R"re(<file\b([^>]*)>)re");
  const std::string id_attr = "id=\"" + file_id + "\"";
  std::string freq;
  for (std::sregex_iterator it(expanded.begin(), expanded.end(), file_re), end; it != end; ++it) {
    const std::string attrs = (*it)[1];
    std::smatch m;
    static const std::regex freq_re(R"re(output_freq="([^"]+)")re");
    if (attrs.find(" " + id_attr) == std::string::npos) continue;
    if (std::regex_search(attrs, m, freq_re)) freq = m[1];
  }
  if (freq.empty()) throw std::runtime_error("ancillary: no output_freq for the file " + file_id + " in iodef.xml");
  return parse_frequency(freq, dt);
}




// seconds_from_date (see time_axis.hpp)
double seconds_from_date(const Date& d, const Date& time_origin) {
  if (d.seconds() < time_origin.seconds() && d.year != time_origin.year) {
    // XIOS takes a date of an earlier year as one of the origin's year (CDate::operator Time), and lfric_xios_utils_mod adds the difference
    // of the years times the length of the date's year: exact for the year before the origin's
    const auto year_start = [](const int year) { return Date{year, 1, 1, 0.0}.seconds(); };
    const double second_of_year = d.seconds() - year_start(d.year), year_length = year_start(d.year + 1) - year_start(d.year);
    return year_start(time_origin.year) + second_of_year + (d.year - time_origin.year) * year_length;
  }
  return d.seconds();
}

void shift_forward(Axis& a) {
  if (a.yearly) a.time_data[0].year += 1;
  std::rotate(a.time_data.begin(), a.time_data.begin() + 1, a.time_data.end());
  std::rotate(a.index_data.begin(), a.index_data.begin() + 1, a.index_data.end());
  if (a.window_size > 2) ++a.current_window;
}

// setup (the dates of the next update and population) and align
void setup_axis(Axis& a, const Date& start, const Date& time_origin, const Dur& update) {
  a.update = update;
  a.next_update = add(start, a.update);
  a.next_population = add(time_origin, a.population);
  while (!(start.seconds() < a.next_population.seconds())) a.next_population = add(a.next_population, a.population);
  a.time_data = read_time_data(a.path);
  a.index_data.resize(a.time_data.size());
  for (std::size_t i = 0; i < a.index_data.size(); ++i) a.index_data[i] = static_cast<int>(i);
  const Date& model_date = start;
  if (a.yearly) {
    for (std::size_t i = 0; i < a.time_data.size(); ++i) {
      const int shift = model_date.year - a.time_data[0].year - 1;
      for (Date& d : a.time_data) d.year += shift;
    }
    bool found = false;
    for (std::size_t i = 0; i < a.time_data.size() * 2; ++i) {
      if (a.time_data[0].seconds() <= model_date.seconds() && model_date.seconds() < a.time_data[1].seconds()) {
        found = true;
        break;
      }
      shift_forward(a);
    }
    if (!found) throw std::runtime_error("ancillary: cannot align the yearly time axis of " + a.path);
    return;
  }
  // the dates are real: rotate the records until the first is at or before the model date and the second after it
  if (a.time_data.size() == 1) {
    // (a single record: within 24 hours before the model date)
    const double t = a.time_data[0].seconds(), now = model_date.seconds();
    if (!(now - 86400.0 <= t && t <= now))
      throw std::runtime_error("ancillary: the single time of " + a.name + " is not within 24 hours of the model start");
    return;
  }
  for (std::size_t i = 0; i < a.time_data.size(); ++i) {
    if (a.time_data[0].seconds() <= model_date.seconds() && model_date.seconds() < a.time_data[1].seconds()) return;
    shift_forward(a);
  }
  throw std::runtime_error("ancillary: model start date out of bounds for time axis " + a.name);
}

// update_fields: read the window's records (the next window_size of index_data)
void read_window(Axis& a) {
  a.window.assign(a.index_data.begin(), a.index_data.begin() + a.window_size);
  a.current_window = 1;
  for (const AxisField& f : a.fields) log_event("Reading " + f.field);
}

// The window of interpolation at the model date: the records of the two entries from current_window
Window window_of(const Axis& a, const Date& model_date, const Date& time_origin) {
  if (a.current_window + 1 > a.window_size)
    throw std::runtime_error("ancillary: the window of " + a.name + " moved past the records read (the update frequency is too long)");
  Window w;
  w.rec1 = a.window[static_cast<std::size_t>(a.current_window - 1)];
  w.rec2 = a.window[static_cast<std::size_t>(a.current_window)];
  w.window_dt = seconds_from_date(a.time_data[1], time_origin) - seconds_from_date(a.time_data[0], time_origin);
  w.window_time = seconds_from_date(model_date, time_origin) - seconds_from_date(a.time_data[0], time_origin);
  return w;
}

// interp_field_1d: dData = f2 - f1; gradient = dt_recip dData; gradient = window_time gradient; f1 + gradient
double interpolate(const Window& w, const double f1, const double f2) {
  const double dt_recip = 1.0 / w.window_dt;
  const double d_data = f2 - f1;
  double gradient = dt_recip * d_data;
  gradient = w.window_time * gradient;
  return f1 + gradient;
}
}  // namespace gungho_model::ancil
