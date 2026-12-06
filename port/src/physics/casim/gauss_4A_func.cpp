// module gauss_casim_micro (gauss_4A_func.f90)
#include "physics/casim/gauss_4A_func.hpp"

#include "physics/casim/mphys_switches.hpp"

namespace lfric::physics::casim {

// gaussfunclookup (gauss_4A_func.f90)
void gaussfunclookup(int iq, double& gauss_value, const double* a, const double* b) {
  using gauss_casim_micro::gaussfunc_save;

  if (a != nullptr && b != nullptr) {
    gauss_value = gauss_casim_func(*a, *b);
    gaussfunc_save(iq) = gauss_casim_func(*a, *b);
  } else {
    gauss_value = gaussfunc_save(iq);
  }
}

// gaussfunclookup_2d (gauss_4A_func.f90)
void gaussfunclookup_2d(int iq, double& gauss_value, double a, double b) {
  using gauss_casim_micro::gaussfunc_save_2d;
  using gauss_casim_micro::l_save_2d;
  using gauss_casim_micro::nbins_a;
  using mphys_switches::max_mu;

  int ibin = int((a / max_mu) * (nbins_a - 1)) + 1;
  if (!l_save_2d(ibin, iq)) {
    gauss_value = gauss_casim_func(a, b);
    gaussfunc_save_2d(ibin, iq) = gauss_casim_func(a, b);
    l_save_2d(ibin, iq) = 1;
  } else {
    gauss_value = gaussfunc_save_2d(ibin, iq);
  }
}

// gauss_casim_func (gauss_4A_func.f90)
double gauss_casim_func(double a, double b) {
  const double tmax = 18.0;  // Limit of integration
  const double dt = 0.08;    // step size
  double gauss_sum = 0.0;
  double t1 = 0.5 * dt;
  while (t1 <= tmax) {
    double t2 = 0.5 * dt;
    while (t2 <= tmax) {
      gauss_sum = gauss_sum + fipow(t1 + t2, 2) * std::fabs(frpow(t1, b) - frpow(t2, b)) * frpow(t1, a) *
                                  frpow(t2, a) * std::exp(-(t1 + t2));
      t2 = t2 + dt;
    }
    t1 = t1 + dt;
  }
  return gauss_sum * dt * dt;
}

}  // namespace lfric::physics::casim
