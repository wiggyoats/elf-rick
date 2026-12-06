// Port of casim/distributions.f90 (module distributions).
#include "physics/casim/distributions.hpp"

#include <stdexcept>
#include <string>

#include "physics/casim/lookup.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/passive_fields.hpp"
#include "physics/casim/thresholds.hpp"

namespace lfric::physics::casim {

// initialise_distributions (distributions.f90)
void initialise_distributions(int nz, int nspecies) {
  using namespace distributions;
  dist_lambda = A2<double>(1, nz, 1, nspecies);
  dist_mu = A2<double>(1, nz, 1, nspecies);
  dist_n0 = A2<double>(1, nz, 1, nspecies);
  dist_lams = A3<double>(1, nz, 1, nspecies, 1, 2);
  m1 = A1<double>(1, nz);
  m2 = A1<double>(1, nz);
  m3 = A1<double>(1, nz);
  m3_old = A1<double>(1, nz);
  mphys_parameters::a_s = A1<double>(1, nz);
  mphys_parameters::b_s = A1<double>(1, nz);
}

// Any changes in number should be applied to the prognostic variable rather than just these parameters.
// Currently this is not done. (query_distributions, distributions.f90)
void query_distributions(int ixy_inner, mphys_parameters::hydro_params& params, V2<double> qfields,
                         V2<double> cffields) {
  using namespace distributions;
  using mphys_switches::i_cfg;
  using mphys_switches::i_cfi;
  using mphys_switches::i_cfl;
  using mphys_switches::i_cfr;
  using mphys_switches::i_cfs;
  using mphys_switches::l_adjust_D0;
  using mphys_switches::l_kfsm;
  using mphys_switches::l_limit_psd;
  using mphys_switches::l_prf_cfrac;
  using mphys_switches::max_mu;
  using mphys_switches::max_mu_frac;
  using thresholds::cfliq_small;
  (void)ixy_inner;
  const int nz = mphys_parameters::nz;

  int ispec = uninit_value<int>(), i1 = uninit_value<int>(), i2 = uninit_value<int>(), i3 = uninit_value<int>();
  int i_cf = uninit_value<int>();
  double alpha = uninit_value<double>(), D0 = uninit_value<double>();
  double mu_maxes_calc = uninit_value<double>();
  double cf = uninit_value<double>(), q1_in = uninit_value<double>(), m2_in = uninit_value<double>();
  (void)i3;
  (void)mu_maxes_calc;

  mu_maxes_calc = max_mu_frac * max_mu;

  ispec = params.id;
  i1 = params.i_1m;
  i2 = params.i_2m;
  i3 = params.i_3m;

  for (int k = 1; k <= nz; ++k) {
    dist_lambda(k, ispec) = 0.0;
    dist_mu(k, ispec) = 0.0;
    dist_n0(k, ispec) = 0.0;
    dist_lams(k, ispec, 1) = 0.0;
    dist_lams(k, ispec, 2) = 0.0;
  }

  for (int k = 1; k <= nz; ++k) m1(k) = qfields(k, i1) / params.c_x;
  if (params.l_2m) {
    for (int k = 1; k <= nz; ++k) m2(k) = qfields(k, i2);
  }
  // (the 3rd moment handling is commented out in the Fortran: m3 stays unset)

  if (l_prf_cfrac) {
    switch (ispec) {
      case 1: i_cf = i_cfl; break;  // cloud
      case 2: i_cf = i_cfr; break;  // rain
      case 3: i_cf = i_cfi; break;  // ice
      case 4: i_cf = i_cfs; break;  // snow
      case 5: i_cf = i_cfg; break;  // graupel
      default: throw std::runtime_error("query_distributions: STOP (unknown species id)");
    }
  }

  for (int k = 1; k <= nz; ++k) {
    if (l_prf_cfrac) {
      if (cffields(k, i_cf) > cfliq_small) {
        cf = cffields(k, i_cf);
      } else {
        cf = cfliq_small;  // nonzero value - maybe move cf test higher up
      }
    } else {
      cf = 1.0;
    }

    q1_in = qfields(k, i1) / cf;  // incloud mass
    m2_in = m2(k) / cf;           // incloud number

    if (qfields(k, i1) > 0.0) {
      if (l_kfsm) {
        throw std::runtime_error("query_distributions: l_kfsm (get_slope_generic_kf) not ported");
      } else {
        get_slope_generic(params, dist_n0(k, ispec), dist_lambda(k, ispec), dist_mu(k, ispec), q1_in, &m2_in,
                          &m3(k));
      }  // l_kfsm
    }    // qfields > 0
  }

  if (l_limit_psd && params.l_2m) {
    //-----------------------
    // Adjust D0 if necessary: only conserves mass - not number
    //-----------------------
    if (l_adjust_D0) {
      // Adjust the PSD to limit to the Dmax hydrometeor, default is true
      // NB the Fortran uses cf as left by the previous loop (its value for k = nz)
      for (int k = 1; k <= nz; ++k) {
        if (qfields(k, i1) > 0.0) {
          D0 = (1.0 + dist_mu(k, ispec)) / dist_lambda(k, ispec);
          if (D0 > params.dmax) {
            alpha = D0 / params.dmax;
            dist_lambda(k, ispec) = alpha * dist_lambda(k, ispec);
            dist_n0(k, ispec) = frpow(alpha, params.p1) * dist_n0(k, ispec);
            qfields(k, i2) = dist_n0(k, ispec) * cf;  // grid mean
          }
          if (D0 < params.dmin) {
            alpha = D0 / params.dmin;
            dist_lambda(k, ispec) = alpha * dist_lambda(k, ispec);
            dist_n0(k, ispec) = frpow(alpha, params.p1) * dist_n0(k, ispec);
            qfields(k, i2) = dist_n0(k, ispec) * cf;  // grid mean
          }
        }
      }
    }  // end adjust PSD
  }

  // Final check that distributions do actually make sense.
  for (int k = 1; k <= nz; ++k) {
    if (m1(k) > 0.0) {
      if (params.l_1m && dist_lambda(k, ispec) <= 0.0) {
        throw std::runtime_error("distributions:query_distributions: Unexpected zero or negative lambda: lambda = " +
                                 std::to_string(dist_lambda(k, ispec)));
      }
      if (params.l_2m && dist_n0(k, ispec) <= 0.0) {
        throw std::runtime_error("distributions:query_distributions: Unexpected zero or negative n0: n0 = " +
                                 std::to_string(dist_n0(k, ispec)));
      }
    }  // m1(k) > 0
  }    // k
}

}  // namespace lfric::physics::casim
