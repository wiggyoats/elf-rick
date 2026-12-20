// def_bound (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/def_bound.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// deallocate_bound (def_bound.f90 lines 155-177)
void deallocate_bound(strbound& bound) {
  if (bound.flux_tile.allocated()) bound.flux_tile.deallocate();
  if (bound.t_tile.allocated()) bound.t_tile.deallocate();
  if (bound.frac_tile.allocated()) bound.frac_tile.deallocate();
  if (bound.rho_alb_tile.allocated()) bound.rho_alb_tile.deallocate();
  if (bound.list_tile.allocated()) bound.list_tile.deallocate();
  if (bound.orog_corr.allocated()) bound.orog_corr.deallocate();
  if (bound.flux_ground.allocated()) bound.flux_ground.deallocate();
  if (bound.t_ground.allocated()) bound.t_ground.deallocate();
  if (bound.f_brdf.allocated()) bound.f_brdf.deallocate();
  if (bound.rho_alb.allocated()) bound.rho_alb.deallocate();
  if (bound.cos_zen.allocated()) bound.cos_zen.deallocate();
  if (bound.lit.allocated()) bound.lit.deallocate();
  if (bound.solar_irrad.allocated()) bound.solar_irrad.deallocate();
  if (bound.azim_0.allocated()) bound.azim_0.deallocate();
  if (bound.zen_0.allocated()) bound.zen_0.deallocate();
}

// allocate_bound (def_bound.f90 lines 82-153)
void allocate_bound(strbound& bound, strdim& dimen, strspecdata& sp) {
  if ((!bound.zen_0.allocated())) bound.zen_0.allocate(1, dimen.nd_profile);
  if ((!bound.azim_0.allocated())) bound.azim_0.allocate(1, dimen.nd_profile);
  if ((!bound.solar_irrad.allocated())) bound.solar_irrad.allocate(1, dimen.nd_profile);
  if ((!bound.lit.allocated())) bound.lit.allocate(1, dimen.nd_profile, 0, (dimen.nd_layer + 1));
  if ((!bound.cos_zen.allocated())) bound.cos_zen.allocate(1, dimen.nd_profile, 0, (dimen.nd_layer + 1));
  if ((!bound.rho_alb.allocated())) bound.rho_alb.allocate(1, dimen.nd_profile, 1, dimen.nd_brdf_basis_fnc, 1, sp.dim.nd_band);
  if ((!bound.f_brdf.allocated())) bound.f_brdf.allocate(1, dimen.nd_brdf_basis_fnc, 0, (dimen.nd_brdf_trunc / 2), 0, (dimen.nd_brdf_trunc / 2), 0, dimen.nd_brdf_trunc);
  if ((!bound.t_ground.allocated())) bound.t_ground.allocate(1, dimen.nd_profile);
  if ((!bound.flux_ground.allocated())) bound.flux_ground.allocate(1, dimen.nd_profile, 1, sp.dim.nd_band);
  if ((!bound.orog_corr.allocated())) bound.orog_corr.allocate(1, dimen.nd_profile);
  if ((!bound.list_tile.allocated())) bound.list_tile.allocate(1, dimen.nd_point_tile);
  if ((!bound.rho_alb_tile.allocated())) bound.rho_alb_tile.allocate(1, dimen.nd_point_tile, 1, dimen.nd_brdf_basis_fnc, 1, dimen.nd_tile, 1, sp.dim.nd_band);
  if ((!bound.frac_tile.allocated())) bound.frac_tile.allocate(1, dimen.nd_point_tile, 1, dimen.nd_tile);
  if ((!bound.t_tile.allocated())) bound.t_tile.allocate(1, dimen.nd_point_tile, 1, dimen.nd_tile);
  if ((!bound.flux_tile.allocated())) bound.flux_tile.allocate(1, dimen.nd_point_tile, 1, dimen.nd_tile, 1, sp.dim.nd_band);
}

}  // namespace lfric::physics
