// Fortran-compatible number formatting, so that log lines and checksum files
// written by the port are textually identical to the Fortran ones.
#pragma once

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>

namespace lfric {

// Equivalent of the Fortran edit descriptor Ew.d (e.g. E16.8 -> " -0.56565478E+03").
// Fortran Fw.d: fixed point, asterisks when the value does not fit.
inline std::string fortran_f(const double value, const int width, const int digits) {
  char buf[64];
  std::snprintf(buf, sizeof buf, "%*.*f", width, digits, value);
  std::string out(buf);
  if (static_cast<int>(out.size()) > width) out = std::string(width, '*');
  return out;
}

inline std::string fortran_e(double value, int width, int digits) {
  std::string body;
  if (std::isnan(value)) {
    body = "NaN";
  } else if (std::isinf(value)) {
    body = value < 0 ? "-Infinity" : "Infinity";
  } else if (value == 0.0) {
    body = std::string(std::signbit(value) ? "-" : "") + "0." + std::string(digits, '0') + "E+00";
  } else {
    // C prints d.ddddE+XX with one digit before the point; Fortran prints
    // 0.dddddE+XX. Same significant digits, exponent one higher.
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.*E", digits - 1, std::fabs(value));
    std::string mantissa;
    const char* e = std::strchr(buf, 'E');
    for (const char* p = buf; p < e; ++p)
      if (*p != '.') mantissa += *p;
    const int exponent = std::atoi(e + 1) + 1;
    char ebuf[16];
    if (std::abs(exponent) < 100)
      std::snprintf(ebuf, sizeof ebuf, "E%c%02d", exponent < 0 ? '-' : '+', std::abs(exponent));
    else  // Fortran drops the 'E' when the exponent needs three digits
      std::snprintf(ebuf, sizeof ebuf, "%c%03d", exponent < 0 ? '-' : '+', std::abs(exponent));
    body = std::string(value < 0 ? "-" : "") + "0." + mantissa + ebuf;
  }
  if (static_cast<int>(body.size()) < width) body.insert(0, width - body.size(), ' ');
  return body;
}

// Equivalent of the Fortran edit descriptor Z16 applied to a 64-bit real.
inline std::string fortran_z16(double value, const bool zero_pad = false) {
  std::uint64_t bits;
  std::memcpy(&bits, &value, sizeof bits);
  char buf[32];
  // Fortran's Z16 pads with blanks, not zeros (visible for a value of zero).
  std::snprintf(buf, sizeof buf, zero_pad ? "%016llX" : "%16llX", static_cast<unsigned long long>(bits));
  return buf;
}

}  // namespace lfric
