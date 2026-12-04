// diff_planck_source_mod (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/diff_planck_source_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/planck_flux_band_mod.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_planck.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// diff_planck_source (diff_planck_source_mod.f90 lines 33-211)
void diff_planck_source(strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, strbound& bound, int i_band, int* i_rad_layer_p, double* frac_rad_layer_p, strplanck& planck) {
  using rad_pcf::ip_spherical_harmonic;
  Fa<int, 1> i_rad_layer(i_rad_layer_p, 1, dimen.nd_viewing_level);
  Fa<double, 1> frac_rad_layer(frac_rad_layer_p, 1, dimen.nd_viewing_level);
  constexpr double frac_tile_tol = std::numeric_limits<double>::min();
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "DIFF_PLANCK_SOURCE";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  static lg l_flux_tile = false;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((control.i_angular_integration == ip_spherical_harmonic)) {
    throw std::runtime_error("diff_planck_source: lines 101-109 not ported (not run in the reference cases)");
  }
  { const int _e1 = atm.n_profile;
  for (l = 1; l <= _e1; ++l) {
    planck.flux(l, 0) = planck_flux_band(spectrum, i_band, atm.t_level(l, 0));
  } }
  { const int _e2 = atm.n_layer;
  for (i = 1; i <= _e2; ++i) {
    { const int _e3 = atm.n_profile;
    for (l = 1; l <= _e3; ++l) {
      planck.flux(l, i) = planck_flux_band(spectrum, i_band, atm.t_level(l, i));
      planck.diff(l, i) = (planck.flux(l, i) - planck.flux(l, (i - 1)));
    } }
  } }
  if (control.l_ir_source_quad) {
    { const int _e4 = atm.n_layer;
    for (i = 1; i <= _e4; ++i) {
      { const int _e5 = atm.n_profile;
      for (l = 1; l <= _e5; ++l) {
        planck.diff_2(l, i) = planck_flux_band(spectrum, i_band, atm.t(l, i));
        planck.diff_2(l, i) = (2.0e+00 * (((planck.flux(l, i) + planck.flux(l, (i - 1))) - (2.0e+00 * planck.diff_2(l, i)))));
      } }
    } }
  }
  if (control.l_flux_ground) {
    throw std::runtime_error("diff_planck_source: lines 137-141 not ported (not run in the reference cases)");
  } else {
    { const int _e6 = atm.n_profile;
    for (l = 1; l <= _e6; ++l) {
      planck.flux_ground(l) = planck_flux_band(spectrum, i_band, bound.t_ground(l));
    } }
  }
  if (control.l_tile) {
    { const int _e7 = bound.n_tile;
    for (k = 1; k <= _e7; ++k) {
      if (control.l_flux_tile.allocated()) l_flux_tile = control.l_flux_tile(k);
      { const int _e8 = bound.n_point_tile;
      for (l = 1; l <= _e8; ++l) {
        if ((l_flux_tile && (bound.frac_tile(l, k) > frac_tile_tol))) {
          throw std::runtime_error("diff_planck_source: lines 161-163 not ported (not run in the reference cases)");
        } else if ((bound.frac_tile(l, k) > frac_tile_tol)) {
          planck.flux_tile(l, k) = planck_flux_band(spectrum, i_band, bound.t_tile(l, k));
        } else {
          planck.flux_tile(l, k) = 0.0;
        }
      } }
    } }
    if (control.l_tile_emissivity) {
      throw std::runtime_error("diff_planck_source: lines 174-191 not ported (not run in the reference cases)");
    } else {
      { const int _e9 = bound.n_point_tile;
      for (l = 1; l <= _e9; ++l) {
        planck.flux_ground(bound.list_tile(l)) = (bound.frac_tile(l, 1) * planck.flux_tile(l, 1));
      } }
      { const int _e10 = bound.n_tile;
      for (k = 2; k <= _e10; ++k) {
        { const int _e11 = bound.n_point_tile;
        for (l = 1; l <= _e11; ++l) {
          planck.flux_ground(bound.list_tile(l)) = (planck.flux_ground(bound.list_tile(l)) + (bound.frac_tile(l, k) * planck.flux_tile(l, k)));
        } }
      } }
    }
  }
}

}  // namespace lfric::physics
