// calc_photolysis_incr_mod (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/calc_photolysis_incr_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_qy.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// calc_photolysis_incr (calc_photolysis_incr_mod.f90 lines 30-186)
void calc_photolysis_incr(strspecdata& sp, double* photolysis_rate_incr_p, int nd_profile, int nd_flux_profile, int nd_layer, int nd_esft_term, int nd_abs, double weight_channel_incr, int i_band, lg* l_path_p, int* iex_minor_p, int i_sub, int n_layer, int n_profile, double* k_abs_layer_p, strqy* photol_p) {
  Fa<double, 3> photolysis_rate_incr(photolysis_rate_incr_p, 1, nd_flux_profile, 1, nd_layer, 1, sp.dim.nd_pathway);
  Fa<lg, 1> l_path(l_path_p, 1, sp.dim.nd_pathway);
  Fa<int, 1> iex_minor(iex_minor_p, 1, nd_abs);
  Fa<double, 4> k_abs_layer(k_abs_layer_p, 1, nd_profile, 1, nd_layer, 1, nd_esft_term, 1, nd_abs);
  Fa<strqy, 1> photol(photol_p, 1, sp.photol.n_pathway);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "CALC_PHOTOLYSIS_INCR";
  [[maybe_unused]] int i_wl = uninit_value<int>();
  [[maybe_unused]] int i_gas_last = uninit_value<int>();
  [[maybe_unused]] int i_path = uninit_value<int>();
  [[maybe_unused]] int i_gas = uninit_value<int>();
  [[maybe_unused]] int i_abs = uninit_value<int>();
  [[maybe_unused]] int i_k_sub = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int i_k = uninit_value<int>();
  [[maybe_unused]] double sub_band_work = uninit_value<double>();
  [[maybe_unused]] Fal<double, 2> photol_work; photol_work.allocate(1, n_profile, 1, n_layer);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  i_gas_last = 0;
  sub_band_work = (weight_channel_incr * sp.var.wavelength_sub_band(0, i_sub));
  { const int _e1 = sp.photol.n_pathway;
  for (i_path = 1; i_path <= _e1; ++i_path) {
    i_wl = sp.photol.qy_sub(i_sub, i_path);
    i_gas = sp.photol.pathway_absorber(i_path);
    if (((i_wl > 0) && (sp.map.n_k_sub_band(i_gas, i_sub) > 0))) {
      throw std::runtime_error("calc_photolysis_incr: lines 108-180 not ported (not run in the reference cases)");
    }
  } }
}

}  // namespace lfric::physics
