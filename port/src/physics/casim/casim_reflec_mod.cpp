// casim_reflec_mod (casim_reflec_mod.f90)
#include "physics/casim/casim_reflec_mod.hpp"

#include "physics/casim/mphys_constants.hpp"
#include "physics/casim/mphys_parameters.hpp"

namespace lfric::physics::casim {

// setup_reflec_constants (casim_reflec_mod.f90)
void setup_reflec_constants() {
  using mphys_parameters::cloud_params;
  using mphys_parameters::graupel_params;
  using mphys_parameters::rain_params;
  using mphys_constants::pi;  // special's pi is mphys_constants' pi
  using namespace casim_reflec_mod;

  constexpr double s_ice_density = 900.0;  // [kg m-3]

  kclw = (kliq / 0.93) * fipow((6.0 / pi) / cloud_params.density, 2);
  krain = (kliq / 0.93) * fipow((6.0 / pi) / rain_params.density, 2);
  kgraup = (kice / 0.93) * fipow((6.0 / pi) / graupel_params.density, 2);
  kice_a = (kice / 0.93) * fipow((6.0 / pi) / s_ice_density, 2);
  kice_c = (kice / 0.93) * fipow((6.0 / pi) / s_ice_density, 2);
}

// casim_reflec (casim_reflec_mod.f90): radar reflectivity diagnostic, not ported
void casim_reflec(int, int, int, V1<double>, V2<double>, V2<double>, V1<double>, V1<double>, V1<double>,
                  V1<double>, V1<double>, V1<double>) {
  throw std::runtime_error("casim_reflec: radar reflectivity diagnostic not ported");
}

}  // namespace lfric::physics::casim
