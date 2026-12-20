// module special (special.f90)
#include "physics/casim/special.hpp"

#include <cfloat>

namespace lfric::physics::casim {

using special::pi;

namespace {
// gfortran folds the named constant pi**3, pi**4, pi**5 at compile time with MPFR (correctly
// rounded), unlike a run-time x**n (repeated multiplication). Reproduce that exactly.
inline double pi_pow_cr(int n) {
  __float128 r = 1;
  for (int i = 0; i < n; ++i) r *= (__float128)pi;
  return double(r);
}
}  // namespace

// set_gammalookup (special.f90)
void set_gammalookup(double xmin, double xmax, double dx) {
  using namespace special;
  gammalookup_xmin = xmin;
  gammalookup_xmax = xmax;
  gammalookup_dx = dx;

  int nargs = int(std::ceil((xmax - xmin) / dx + 1));
  gammalookup_arg = A1<double>(1, nargs);
  gammalookup_val = A1<double>(1, nargs);

  double arg = xmin;
  for (int i = 1; i <= nargs; ++i) {
    gammalookup_arg(i) = arg;
    gammalookup_val(i) = gammafunc1(arg);
    arg = arg + dx;
  }
}

// gammalookup (special.f90)
double gammalookup(double x) {
  using namespace special;
  const double xmin = 1e-12, xmax = 100.0, dx = .0001;

  if (!l_gammalookup_set) {
    set_gammalookup(xmin, xmax, dx);
    l_gammalookup_set = true;
  }
  // Locate x in table
  int i_minus = int((x - gammalookup_xmin) / gammalookup_dx) + 1;
  return 0.5 * (gammalookup_val(i_minus) + gammalookup_val(i_minus + 1));
}

// gammafunc1 (special.f90)
double gammafunc1(double x) {
  double f = DBL_MAX;
  double g = 1;
  double z = x;
  if ((z + double(int(std::fabs(z)))) != 0) {
    while (z < 3) {
      g = g * z;
      z = z + 1;
    }
    // Stirling's formula
    f = (1.0 - 2.0 * (1 - 2.0 / (3.0 * z * z)) / (7.0 * z * z)) / (30.0 * z * z);
    f = (1.0 - f) / (12.0 * z) + z * (std::log(z) - 1);
    f = (std::exp(f) / g) * std::sqrt(2.0 * pi / z);
  }
  return f;
}

// erfg (special.f90)
double erfg(double x, int c) {
  double z = x;
  int cc = c;
  double f;
  int j;

  if (std::fabs(z) < 1e-10) {
    f = 0.0;
  } else if (std::fabs(z) < 1.5) {
    j = 3 + int(9 * std::fabs(z));
    f = 1;
    while (j != 0) {
      f = 1.0 + f * fipow(z, 2) * (.5 - j) / (j * (.5 + j));
      j = j - 1;
    }
    f = cc + f * z * (2.0 - 4.0 * cc) / std::sqrt(pi);
  } else {
    cc = cc * int(std::fabs(z) / z);
    j = 3 + int(32 / std::fabs(z));
    f = 0.0;
    while (j != 0) {
      f = 1.0 / (f * j + std::sqrt(2.0 * z * z));
      j = j - 1;
    }
    f = f * (cc * cc + cc - 1.0) * std::sqrt(2.0 / pi) * std::exp(-z * z) + (1.0 - cc);
  }

  f = f * ((1 - c) * std::fabs(z) / z + c);
  return f;
}

// casim_erfc (special.f90)
double casim_erfc(double x) { return std::erfc(x); }

// erfinv1 (special.f90)
double erfinv1(double x) {
  const double pi3 = pi_pow_cr(3), pi4 = pi_pow_cr(4), pi5 = pi_pow_cr(5);
  return .5 * std::sqrt(pi) *
         (x + pi / 12.0 * x * x * x + 7.0 / 480.0 * pi * pi * fipow(x, 5) +
          127.0 / 40320 * pi3 * fipow(x, 7) + 4369.0 / 5806080 * pi4 * fipow(x, 9) +
          34807.0 / 182476800.0 * pi5 * fipow(x, 11));
}

// erfinv2 (special.f90)
double erfinv2(double x) {
  double diff = 9999.0;
  double work_old = .2;
  double work = 1.0;
  while (std::fabs(diff) > 1e-3) {
    double erfx = std::erf(work) - x;
    double erfx_old = std::erf(work_old) - x;
    diff = -erfx * (work_old - work) / (erfx_old - erfx);
    work_old = work;
    work = work + diff;
  }
  return work;
}

// erfinv3 (special.f90)
double erfinv3(double x, const double* tol) {
  double tolval = 1e-3;
  if (tol != nullptr) tolval = *tol;
  double work;
  if (std::fabs(x) > .95) {
    work = erfinv1(x);
  } else {
    double diff = 9999.0;
    work = erfinv1(x);
    while (std::fabs(diff) > tolval) {
      double erfx = std::erf(work) - x;
      double derfx = 2.0 * std::exp(-work * work) / std::sqrt(pi);
      diff = -erfx / derfx;
      work = work + diff;
    }
  }
  return work;
}

}  // namespace lfric::physics::casim
