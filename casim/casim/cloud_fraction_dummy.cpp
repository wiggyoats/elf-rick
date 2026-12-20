// Port of CASIM cloud_fraction_dummy.f90 (module cloud_frac_scheme).
#include "physics/casim/cloud_fraction_dummy.hpp"

namespace lfric::physics::casim {

// cloud_frac_casim_mphys (cloud_fraction_dummy.f90)
void cloud_frac_casim_mphys(int k, double pressure, double T_in, double T_l, double rhcrit_lev, double qs,
                            double qv, double cloud_mass, double qfields, double& cloud_mass_new) {
  (void)k; (void)pressure; (void)T_in; (void)T_l; (void)rhcrit_lev; (void)qs; (void)qv; (void)qfields;
  cloud_mass_new = cloud_mass;
}

}  // namespace lfric::physics::casim
