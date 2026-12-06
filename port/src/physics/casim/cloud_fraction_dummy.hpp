// Port of CASIM cloud_fraction_dummy.f90 (module cloud_frac_scheme): dummy cloud fraction scheme.
#pragma once
#include "physics/casim/casim_common.hpp"

namespace lfric::physics::casim {

// cloud_frac_casim_mphys (cloud_fraction_dummy.f90): the dummy returns the old cloud mass.
void cloud_frac_casim_mphys(int k, double pressure, double T_in, double T_l, double rhcrit_lev, double qs,
                            double qv, double cloud_mass, double qfields, double& cloud_mass_new);

}  // namespace lfric::physics::casim
