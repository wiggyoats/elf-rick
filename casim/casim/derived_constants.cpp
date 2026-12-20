// module derived_constants (derived_constants.f90)
#include "physics/casim/derived_constants.hpp"

#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/special.hpp"

namespace lfric::physics::casim {

// set_constants (derived_constants.f90)
void set_constants() {
  using mphys_parameters::a2_r;
  using mphys_parameters::a_r;
  using mphys_parameters::b2_r;
  using mphys_parameters::b_r;
  using mphys_parameters::f2_r;
  using mphys_parameters::f_r;
  using mphys_parameters::ice_params;
  using mphys_parameters::nucleated_ice_mass;
  using mphys_parameters::nucleated_ice_radius;
  using mphys_parameters::rain_params;
  using mphys_switches::l_abelshipway;
  using special::pi;

  if (l_abelshipway) {  // override any other fallspeed settings

    rain_params.a_x = 4854.1;
    rain_params.b_x = 1.0;
    rain_params.f_x = 195.0;
    rain_params.a2_x = -446.009;
    rain_params.b2_x = 0.782127;
    rain_params.f2_x = 4085.35;

    a_r = 4854.1;
    b_r = 1.0;
    f_r = 195.0;
    a2_r = -446.009;
    b2_r = 0.782127;
    f2_r = 4085.35;
  }

  nucleated_ice_radius = 10.0e-6;
  nucleated_ice_mass = 4.0 / 3.0 * pi * ice_params.density * fipow(nucleated_ice_radius, 3);
}

}  // namespace lfric::physics::casim
