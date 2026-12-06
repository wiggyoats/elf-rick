// def_spherical_geometry (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/def_spherical_geometry.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_dimen.hpp"

namespace lfric::physics {

// allocate_sph (def_spherical_geometry.f90 lines 69-128)
void allocate_sph(strsphgeo& sph, strdim& dimen) {
  if ((!sph.common.path_base.allocated())) sph.common.path_base.allocate(1, dimen.nd_profile, 0, (dimen.nd_layer + 1));
  if ((!sph.common.path.allocated())) sph.common.path.allocate(1, dimen.nd_profile, 1, dimen.nd_layer, 0, (dimen.nd_layer + 1));
  if ((!sph.common.path_div.allocated())) sph.common.path_div.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  if ((!sph.common.trans_0_cloud.allocated())) sph.common.trans_0_cloud.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer, 0, (dimen.nd_layer + 1));
  if ((!sph.common.flux_inc_direct.allocated())) sph.common.flux_inc_direct.allocate(1, dimen.nd_profile, 0, (dimen.nd_layer + 1));
  if ((!sph.common.adjust_solar_ke.allocated())) sph.common.adjust_solar_ke.allocate(1, dimen.nd_profile, 0, (dimen.nd_layer + 1));
  if ((!sph.clear.trans_0.allocated())) sph.clear.trans_0.allocate(1, dimen.nd_profile, 0, (dimen.nd_layer + 1));
  if ((!sph.clear.flux_direct.allocated())) sph.clear.flux_direct.allocate(1, dimen.nd_profile, 0, (dimen.nd_layer + 1));
  if ((!sph.clear.flux_direct_div.allocated())) sph.clear.flux_direct_div.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  if ((!sph.allsky.trans_0.allocated())) sph.allsky.trans_0.allocate(1, dimen.nd_profile, 0, (dimen.nd_layer + 1));
  if ((!sph.allsky.flux_direct.allocated())) sph.allsky.flux_direct.allocate(1, dimen.nd_profile, 0, (dimen.nd_layer + 1));
  if ((!sph.allsky.flux_direct_div.allocated())) sph.allsky.flux_direct_div.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
}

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
