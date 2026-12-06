// Port of CASIM which_mode_to_use.f90.
#include "physics/casim/which_mode_to_use.hpp"

#include "physics/casim/lognormal_funcs.hpp"
#include "physics/casim/mphys_constants.hpp"
#include "physics/casim/mphys_switches.hpp"

namespace lfric::physics::casim {

// which_mode (which_mode_to_use.f90)
void which_mode(double dm, double dn, double r1_in, double r2_in, double density, double sigma, double& dm1,
                double& dm2, double& dn1, double& dn2) {
  using mphys_constants::pi;
  using mphys_switches::l_aeroproc_midway;
  using namespace which_mode_to_use;

  double rm = uninit_value<double>();  // mean radius of increment
  double gamma_var = uninit_value<double>();
  double r1 = uninit_value<double>(), r2 = uninit_value<double>();
  double r1_3 = uninit_value<double>(), r2_3 = uninit_value<double>();
  double ftpi = uninit_value<double>();
  double rftpi = uninit_value<double>();
  double r_thresh = uninit_value<double>();

  dm1 = 0.0;
  dm2 = 0.0;
  dn1 = 0.0;
  dn2 = 0.0;

  if (dm * dn > 0.0) {
    // dm and dn should be positive and of the same sign
    if (r1_in > 0.0) {
      r1 = fmin2(max_accumulation_mean_radius, r1_in);
    } else {
      r1 = max_accumulation_mean_radius;
    }
    r2 = fmax2(min_coarse_mean_radius, r2_in);

    if (l_aeroproc_midway) {
      r_thresh = (r1 + r2) / 2.0;
    } else {
      r_thresh = r2;
    }

    ftpi = pi * 4. / 3.;
    rftpi = 1. / ftpi;

    if (l_aeroproc_midway) {
      rm = mntorm(dm, dn, density, sigma);
    } else {
      rm = frpow(rftpi * dm / dn / density, 1.0 / 3.0);
    }

    if (imethod == isimple_method) {
      if (rm >= r_thresh_fixed) {
        dm1 = 0.0;
        dn1 = 0.0;
        dm2 = dm;
        dn2 = dn;
      } else {
        dm1 = dm;
        dn1 = dn;
        dm2 = 0.0;
        dn2 = 0.0;
      }
    } else {
      if (rm >= r_thresh) {
        dm1 = 0.0;
        dn1 = 0.0;
        dm2 = dm;
        dn2 = dn;
      } else if (rm < r1 || l_aeroproc_midway) {
        dm1 = dm;
        dn1 = dn;
        dm2 = 0.0;
        dn2 = 0.0;
      } else {
        r1_3 = r1 * r1 * r1;
        r2_3 = r2 * r2 * r2;
        gamma_var = (rm * rm * rm - r1_3) / (r2_3 - r1_3);
        dn2 = dn * (gamma_var);
        dn1 = dn - dn2;
        if (l_aeroproc_midway) {
          dm2 = ftpi * density * r2_3 * dn2 * std::exp(4.5 * fipow(std::log(sigma), 2));
        } else {
          dm2 = ftpi * density * r2_3 * dn2;
        }

        dm1 = dm - dm2;
      }
    }
  }
}

}  // namespace lfric::physics::casim
