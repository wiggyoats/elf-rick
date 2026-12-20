// Shared science algorithms: ports of sci_assign_field_random_range_alg_mod,
// sci_checksum_alg_mod and sci_field_minmax_alg_mod.
#pragma once
#include <cstdio>
#include <cstring>
#include <cstdint>

#include <cstdlib>
#include <initializer_list>
#include <string>
#include <utility>
#include <vector>

#include "infrastructure/constants.hpp"
#include "infrastructure/field.hpp"
#include "infrastructure/fortran_format.hpp"
#include "infrastructure/gfortran_random.hpp"
#include "infrastructure/log.hpp"
#include "science/builtins.hpp"

namespace lfric {

// Fills a field with random values in [range_min, range_max), drawing from
// `rng` in the same order as the Fortran kernel loop.
void assign_field_random_range(Field& field, r_def range_min, r_def range_max, GfortranRandom& rng);

// Writes "<model_name>-checksums.txt" with the field's sum of squares in hex.
// Returns the checksum.
r_def checksum_alg(const std::string& model_name, const Field& field, const std::string& name);

// As above for several fields, one line each in the order given.
void checksum_alg(const std::string& model_name, const std::vector<std::pair<Field, std::string>>& fields);

// Logs "Min/max <label> = <min> <max>".
template <class Real>
void log_field_minmax(const LogLevel level, const std::string& label, const FieldT<Real>& field) {
  if (!Logger::instance().at_level(level)) return;
  Real fmin, fmax;
  builtins::field_min_max(field, fmin, fmax);
  log_event("Min/max " + label + " = " + fortran_e(fmin, 16, 8) + fortran_e(fmax, 16, 8), level);
}

// Debugging aid: with the environment variable LFRIC_TRACE set, logs
// "DBG <name> <hex>" where the hex is the bit pattern of the field's ordered
// sum of squares. The same lines can be added to the Fortran (an
// X_innerproduct_X into an r_def scalar, written with Z16.16) to find where
// two runs first differ.
inline bool trace_enabled() {
  static const bool on = std::getenv("LFRIC_TRACE") != nullptr;
  return on;
}
template <class Real>
void trace(const std::string& name, const FieldT<Real>& field) {
  if (trace_enabled()) log_event("DBG " + name + " " + fortran_z16(builtins::X_innerproduct_X(field, true), true));
}
// Bit-exact hash of a field's owned values (XOR of each value's bits rotated
// left by its 1-based index mod 64), as the instrumented Fortran's xh.
template <class Real>
void trace_bits(const std::string& name, const FieldT<Real>& field) {
  if (!trace_enabled()) return;
  const auto d = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), field.data());
  std::uint64_t h = 0;
  for (int i = 0; i < field.fs().last_dof_owned(); ++i) {
    const double v = static_cast<double>(d(i));
    std::uint64_t bits;
    std::memcpy(&bits, &v, sizeof bits);
    const int r = (i + 1) % 64;
    h ^= r == 0 ? bits : (bits << r) | (bits >> (64 - r));
  }
  char buf[32];
  std::snprintf(buf, sizeof buf, "%016llX", static_cast<unsigned long long>(h));
  log_event("DBG " + name + " " + buf);
}
inline void trace(const std::string& name, std::initializer_list<r_def> values) {
  if (!trace_enabled()) return;
  std::string line = "DBG " + name;
  for (const r_def v : values) line += " " + fortran_z16(v, true);
  log_event(line);
}

}  // namespace lfric
