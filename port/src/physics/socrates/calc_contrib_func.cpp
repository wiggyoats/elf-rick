// calc_contrib_func (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/calc_contrib_func.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_ccf.hpp"
#include "physics/socrates/modules/diffusivity_factor.hpp"
#include "physics/socrates/def_ss_prop.hpp"

namespace lfric::physics {

// calc_contrib_func (calc_contrib_func.f90 lines 29-117)
void calc_contrib_func(int n_profile, int n_layer, int n_cloud_top, double* plev_p, double* planck_flux_band_p, str_ss_prop& ss_prop, double* contrib_funci_part_p, double* contrib_funcf_part_p, int nd_profile, int nd_layer) {
  using rad_ccf::pi;
  using diffusivity_factor::diffusivity_factor_cf;
  Fa<double, 2> plev(plev_p, 1, nd_profile, 0, nd_layer);
  Fa<double, 2> planck_flux_band(planck_flux_band_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> contrib_funci_part(contrib_funci_part_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> contrib_funcf_part(contrib_funcf_part_p, 1, nd_profile, 1, nd_layer);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "CALC_CONTRIB_FUNC";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> tau_clr_f; tau_clr_f.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> tau_clr_sum; tau_clr_sum.allocate(1, nd_profile, 0, nd_layer);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  {
    const auto _l8 = fview(tau_clr_sum.sec<1>(RG(1, n_profile, 1), IX(0)));
    for (int _i1 = 1; _i1 <= _l8.ext[0]; ++_i1)
      _l8.at(_i1) = 0.0;
  }
  { const int _e9 = (n_cloud_top - 1);
  for (i = 1; i <= _e9; ++i) {
    { const int _e10 = n_profile;
    for (l = 1; l <= _e10; ++l) {
      tau_clr_f(l, i) = ss_prop.tau_clr(l, i);
    } }
  } }
  { const int _e11 = n_layer;
  for (i = n_cloud_top; i <= _e11; ++i) {
    { const int _e12 = n_profile;
    for (l = 1; l <= _e12; ++l) {
      tau_clr_f(l, i) = ss_prop.tau(l, i, 0);
    } }
  } }
  { const int _e13 = n_layer;
  for (i = 1; i <= _e13; ++i) {
    { const int _e14 = n_profile;
    for (l = 1; l <= _e14; ++l) {
      tau_clr_sum(l, i) = [&]() { const auto _v22 = fview(tau_clr_f.sec<1>(IX(l), RG(1, i, 1))); double _acc = double(0); for (int _i15 = 1; _i15 <= _v22.ext[0]; ++_i15) { _acc = _acc + (_v22.at(_i15)); } return _acc; }();
      contrib_funci_part(l, i) = (((((std::exp((-tau_clr_sum(l, (i - 1)))) - std::exp((-tau_clr_sum(l, i))))) * planck_flux_band(l, i)) / pi) / ((std::log10(plev(l, i)) - std::log10(plev(l, (i - 1))))));
      contrib_funcf_part(l, i) = ((((2.0 * ((std::exp((-(diffusivity_factor_cf * tau_clr_sum(l, (i - 1))))) - std::exp((-(diffusivity_factor_cf * tau_clr_sum(l, i))))))) * planck_flux_band(l, i)) / diffusivity_factor_cf) / ((std::log10(plev(l, i)) - std::log10(plev(l, (i - 1))))));
    } }
  } }
}

}  // namespace lfric::physics
