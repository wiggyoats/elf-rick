// monochromatic_gas_flux (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/monochromatic_gas_flux.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/vectlib_mod.hpp"

namespace lfric::physics {

// monochromatic_gas_flux (monochromatic_gas_flux.f90 lines 31-208)
void monochromatic_gas_flux(int n_profile, int n_layer, double* tau_gas_p, int isolir, double* sec_0_p, double* flux_inc_direct_p, double* flux_inc_down_p, double* diff_planck_p, double* d_planck_flux_surface_p, double* diffuse_albedo_p, double* direct_albedo_p, double diffusivity_factor, double* flux_direct_p, double* flux_diffuse_p, int nd_profile, int nd_layer) {
  using rad_pcf::ip_infra_red;
  using rad_pcf::ip_solar;
  Fa<double, 2> tau_gas(tau_gas_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> sec_0(sec_0_p, 1, nd_profile);
  Fa<double, 1> flux_inc_direct(flux_inc_direct_p, 1, nd_profile);
  Fa<double, 1> flux_inc_down(flux_inc_down_p, 1, nd_profile);
  Fa<double, 2> diff_planck(diff_planck_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> d_planck_flux_surface(d_planck_flux_surface_p, 1, nd_profile);
  Fa<double, 1> diffuse_albedo(diffuse_albedo_p, 1, nd_profile);
  Fa<double, 1> direct_albedo(direct_albedo_p, 1, nd_profile);
  Fa<double, 2> flux_direct(flux_direct_p, 1, nd_profile, 0, nd_layer);
  Fa<double, 2> flux_diffuse(flux_diffuse_p, 1, nd_profile, 1, ((2 * nd_layer) + 2));
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "MONOCHROMATIC_GAS_FLUX";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> trans; trans.allocate(1, n_profile, 1, n_layer);
  [[maybe_unused]] Fal<double, 2> trans_in; trans_in.allocate(1, n_profile, 1, n_layer);
  [[maybe_unused]] Fal<double, 2> source_up; source_up.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> source_down; source_down.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] double eps_r = uninit_value<double>();
  [[maybe_unused]] double sq_eps_r = uninit_value<double>();
  [[maybe_unused]] Fal<double, 1> temp; temp.allocate(1, n_profile);
  [[maybe_unused]] Fal<double, 1> temp_in; temp_in.allocate(1, n_profile);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  eps_r = std::numeric_limits<double>::epsilon();
  sq_eps_r = std::sqrt(eps_r);
  { const int _e1 = n_layer;
  for (i = 1; i <= _e1; ++i) {
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      trans_in(l, i) = (-(diffusivity_factor * tau_gas(l, i)));
    } }
  } }
  exp_v((n_layer * n_profile), trans_in.p, trans.p);
  if ((isolir == ip_solar)) {
    throw std::runtime_error("monochromatic_gas_flux: lines 141-146 not ported (not run in the reference cases)");
  } else if ((isolir == ip_infra_red)) {
    { const int _e3 = n_layer;
    for (i = 1; i <= _e3; ++i) {
      { const int _e4 = n_profile;
      for (l = 1; l <= _e4; ++l) {
        source_up(l, i) = (((((1.0e+00 - trans(l, i)) + sq_eps_r)) * diff_planck(l, i)) / (((diffusivity_factor * tau_gas(l, i)) + sq_eps_r)));
        source_down(l, i) = (-source_up(l, i));
      } }
    } }
  }
  if ((isolir == ip_solar)) {
    throw std::runtime_error("monochromatic_gas_flux: lines 160-171 not ported (not run in the reference cases)");
  }
  { const int _e5 = n_profile;
  for (l = 1; l <= _e5; ++l) {
    flux_diffuse(l, 2) = flux_inc_down(l);
  } }
  { const int _e6 = n_layer;
  for (i = 1; i <= _e6; ++i) {
    { const int _e7 = n_profile;
    for (l = 1; l <= _e7; ++l) {
      flux_diffuse(l, ((2 * i) + 2)) = ((trans(l, i) * flux_diffuse(l, (2 * i))) + source_down(l, i));
    } }
  } }
  if ((isolir == ip_solar)) {
    throw std::runtime_error("monochromatic_gas_flux: lines 187-191 not ported (not run in the reference cases)");
  } else {
    { const int _e8 = n_profile;
    for (l = 1; l <= _e8; ++l) {
      flux_diffuse(l, ((2 * n_layer) + 1)) = (d_planck_flux_surface(l) + (diffuse_albedo(l) * flux_diffuse(l, ((2 * n_layer) + 2))));
    } }
  }
  { const int _e9 = 1; const int _s10 = (-1);
  for (i = n_layer; _s10 > 0 ? i <= _e9 : i >= _e9; i += _s10) {
    { const int _e11 = n_profile;
    for (l = 1; l <= _e11; ++l) {
      flux_diffuse(l, ((2 * i) - 1)) = ((trans(l, i) * flux_diffuse(l, ((2 * i) + 1))) + source_up(l, i));
    } }
  } }
}

}  // namespace lfric::physics
