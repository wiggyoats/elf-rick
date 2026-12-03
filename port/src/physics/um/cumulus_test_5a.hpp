// cumulus_test (UM convection/cumulus_test_5a.f90): tests for cumulus in a diagnosed well-mixed layer.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void cumulus_test(int npnts, int mbl, V1<int> ntml, V1<int> k_plume, V1<double> zhpar, V1<double> land_frac,
                  V2<double> qw, V2<double> cloud_fraction, V2<double> z_theta, V1<double> z_lcl, V1<int> nlcl,
                  V1<int> cumulus);

}  // namespace lfric::physics
