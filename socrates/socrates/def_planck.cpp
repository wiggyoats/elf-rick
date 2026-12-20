// def_planck (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/def_planck.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_dimen.hpp"

namespace lfric::physics {

// allocate_planck (def_planck.f90 lines 52-84)
void allocate_planck(strplanck& planck, strdim& dimen) {
  if ((!planck.flux.allocated())) planck.flux.allocate(1, dimen.nd_profile, 0, dimen.nd_layer);
  if ((!planck.diff.allocated())) planck.diff.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  if ((!planck.diff_2.allocated())) planck.diff_2.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  if ((!planck.flux_ground.allocated())) planck.flux_ground.allocate(1, dimen.nd_profile);
  if ((!planck.flux_tile.allocated())) planck.flux_tile.allocate(1, dimen.nd_point_tile, 1, dimen.nd_tile);
  if ((!planck.radiance.allocated())) planck.radiance.allocate(1, dimen.nd_radiance_profile, 1, dimen.nd_viewing_level);
}

// deallocate_planck (def_planck.f90 lines 86-99)
void deallocate_planck(strplanck& planck) {
  if (planck.radiance.allocated()) planck.radiance.deallocate();
  if (planck.flux_tile.allocated()) planck.flux_tile.deallocate();
  if (planck.flux_ground.allocated()) planck.flux_ground.deallocate();
  if (planck.diff_2.allocated()) planck.diff_2.deallocate();
  if (planck.diff.allocated()) planck.diff.deallocate();
  if (planck.flux.allocated()) planck.flux.deallocate();
}

}  // namespace lfric::physics
