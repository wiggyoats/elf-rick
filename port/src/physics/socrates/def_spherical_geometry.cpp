// def_spherical_geometry (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/def_spherical_geometry.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// deallocate_sph (def_spherical_geometry.f90 lines 130-161)
void deallocate_sph(strsphgeo& sph) {
  if (sph.allsky.flux_direct_div.allocated()) sph.allsky.flux_direct_div.deallocate();
  if (sph.allsky.flux_direct.allocated()) sph.allsky.flux_direct.deallocate();
  if (sph.allsky.trans_0.allocated()) sph.allsky.trans_0.deallocate();
  if (sph.clear.flux_direct_div.allocated()) sph.clear.flux_direct_div.deallocate();
  if (sph.clear.flux_direct.allocated()) sph.clear.flux_direct.deallocate();
  if (sph.clear.trans_0.allocated()) sph.clear.trans_0.deallocate();
  if (sph.common.adjust_solar_ke.allocated()) sph.common.adjust_solar_ke.deallocate();
  if (sph.common.flux_inc_direct.allocated()) sph.common.flux_inc_direct.deallocate();
  if (sph.common.trans_0_cloud.allocated()) sph.common.trans_0_cloud.deallocate();
  if (sph.common.path_div.allocated()) sph.common.path_div.deallocate();
  if (sph.common.path.allocated()) sph.common.path.deallocate();
  if (sph.common.path_base.allocated()) sph.common.path_base.deallocate();
}

}  // namespace lfric::physics
