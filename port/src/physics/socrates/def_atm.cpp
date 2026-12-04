// def_atm (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/def_atm.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// deallocate_atm (def_atm.f90 lines 147-167)
void deallocate_atm(stratm& atm) {
  if (atm.gas_mix_ratio.allocated()) atm.gas_mix_ratio.deallocate();
  if (atm.r_level.allocated()) atm.r_level.deallocate();
  if (atm.r_layer.allocated()) atm.r_layer.deallocate();
  if (atm.t_level.allocated()) atm.t_level.deallocate();
  if (atm.p_level.allocated()) atm.p_level.deallocate();
  if (atm.t.allocated()) atm.t.deallocate();
  if (atm.p.allocated()) atm.p.deallocate();
  if (atm.density.allocated()) atm.density.deallocate();
  if (atm.mass.allocated()) atm.mass.deallocate();
  if (atm.viewing_level.allocated()) atm.viewing_level.deallocate();
  if (atm.direction.allocated()) atm.direction.deallocate();
  if (atm.lat.allocated()) atm.lat.deallocate();
  if (atm.lon.allocated()) atm.lon.deallocate();
}

// allocate_atm (def_atm.f90 lines 83-145)
void allocate_atm(stratm& atm, strdim& dimen, strspecdata& sp) {
  if ((!atm.lon.allocated())) atm.lon.allocate(1, dimen.nd_profile);
  if ((!atm.lat.allocated())) atm.lat.allocate(1, dimen.nd_profile);
  if ((!atm.direction.allocated())) atm.direction.allocate(1, dimen.nd_radiance_profile, 1, dimen.nd_direction, 1, 2);
  if ((!atm.viewing_level.allocated())) atm.viewing_level.allocate(1, dimen.nd_viewing_level);
  if ((!atm.mass.allocated())) atm.mass.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  if ((!atm.density.allocated())) atm.density.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  if ((!atm.p.allocated())) atm.p.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  if ((!atm.t.allocated())) atm.t.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  if ((!atm.p_level.allocated())) atm.p_level.allocate(1, dimen.nd_profile, 0, dimen.nd_layer);
  if ((!atm.t_level.allocated())) atm.t_level.allocate(1, dimen.nd_profile, 0, dimen.nd_layer);
  if ((!atm.r_layer.allocated())) atm.r_layer.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  if ((!atm.r_level.allocated())) atm.r_level.allocate(1, dimen.nd_profile, 0, dimen.nd_layer);
  if ((!atm.gas_mix_ratio.allocated())) atm.gas_mix_ratio.allocate(1, dimen.nd_profile, 1, dimen.nd_layer, 1, sp.dim.nd_species);
}

}  // namespace lfric::physics
