// Common includes and types for the C++ port of CASIM (Fortran: lfric_atm working/casim/*.f90).
// Conventions are in the header comment of each casim/*.hpp; the short version:
//  - namespace lfric::physics::casim; module variables live in lfric::physics::casim::<fortran module>
//  - wp = double; Fortran LOGICAL scalar = bool, LOGICAL array element = lg (unsigned char)
//  - arrays: farray.hpp (A1..A4 own storage with Fortran bounds, V1..V4 are views = dummy arguments)
#pragma once

#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

#include "physics/fortran.hpp"
#include "physics/um/f2c_rt.hpp"  // lg
#include "physics/um/farray.hpp"

namespace lfric::physics::casim {

using wp = double;

// type_process: process_rate has an allocatable column_data(:) (1-based).
struct Column {
  std::vector<double> d;
  Column() = default;
  void allocate(int n) { d.assign(std::size_t(n), uninit_value<double>()); }
  bool allocated() const { return !d.empty(); }
  double& operator()(int k) { return d[std::size_t(k - 1)]; }
  const double& operator()(int k) const { return d[std::size_t(k - 1)]; }
  // column_data(:) = value
  void fill(double x) { for (double& v : d) v = x; }
  int size() const { return int(d.size()); }
};

struct process_rate {
  Column column_data;
};

struct process_name {
  int id = 0;         // id for array indexing
  int unique_id = 0;  // unique id for diagnostic identification
  char p_name[21] = {0};
  bool on = false;
};

// Helper: view of a 1-based column slice a(:, j) of a rank-2 view (what a Fortran actual argument a(:,j) is).
template <class T>
inline V1<T> col(V2<T> a, int j) { return V1<T>{&a(a.lo1, j), a.lo1}; }
// Helper: view of the rank-2 slice a(:, :, k) of a rank-3 view.
template <class T>
inline V2<T> slice3(V3<T> a, int k) { return V2<T>{&a(a.lo1, a.lo2, k), a.lo1, a.n1, a.lo2}; }

}  // namespace lfric::physics::casim
