// m3_incs (m3_incs.f90): third-moment increments. mu_init of m3_inc_type2 is optional (pointer).
#pragma once
#include "physics/casim/casim_common.hpp"

namespace lfric::physics::casim {

void m3_inc_type4(double dm3_y, double c_x, double c_y, double p3, double& dm3_x);
void m3_inc_type3(double p1, double p2, double p3, double dm1, double dm2, double& dm3, double mu);
void m3_inc_type2(double m1, double m2, double m3, double p1, double p2, double p3, double dm1, double dm2,
                  double& dm3, const double* mu_init = nullptr);
void m3_inc_type1(double m1, double m2, double dm1, double& dm2);

}  // namespace lfric::physics::casim
