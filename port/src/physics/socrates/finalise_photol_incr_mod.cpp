// finalise_photol_incr_mod (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/finalise_photol_incr_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// finalise_photol_incr (finalise_photol_incr_mod.f90 lines 30-160)
void finalise_photol_incr(strctrl& control, strspecdata& sp, stratm& atm, lg* l_path_p, int nd_flux_profile, int nd_layer, int n_profile, int n_layer, double* photolysis_div_incr_p, double* photolysis_rate_incr_p, double* actinic_flux_incr_p) {
  Fa<lg, 1> l_path(l_path_p, 1, sp.dim.nd_pathway);
  Fa<double, 3> photolysis_div_incr(photolysis_div_incr_p, 1, nd_flux_profile, 1, nd_layer, 1, sp.dim.nd_pathway);
  Fa<double, 3> photolysis_rate_incr(photolysis_rate_incr_p, 1, nd_flux_profile, 1, nd_layer, 1, sp.dim.nd_pathway);
  Fa<double, 2> actinic_flux_incr(actinic_flux_incr_p, 1, nd_flux_profile, 1, nd_layer);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "FINALISE_PHOTOL_INCR";
  [[maybe_unused]] int i_gas_last = uninit_value<int>();
  [[maybe_unused]] int i_path = uninit_value<int>();
  [[maybe_unused]] int i_gas = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] double photol_work = uninit_value<double>();
  [[maybe_unused]] double threshold_wavenumber = uninit_value<double>();
  [[maybe_unused]] Fal<double, 2> photol_rate_work; photol_rate_work.allocate(1, n_profile, 1, n_layer);
  static double tol = std::sqrt(std::numeric_limits<double>::min());
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  i_gas_last = 0;
  { const int _e1 = sp.photol.n_pathway;
  for (i_path = 1; i_path <= _e1; ++i_path) {
    if (l_path(i_path)) {
      throw std::runtime_error("finalise_photol_incr: lines 101-154 not ported (not run in the reference cases)");
    }
  } }
}

}  // namespace lfric::physics
