// set_dependent_constants (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/set_dependent_constants.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/gen/raise_error.hpp"

namespace lfric::physics::cm {

// set_dependent_constants (set_dependent_constants.f90 lines 34-230)
void set_dependent_constants() {
  using comorph_constants_mod::newline;
  using comorph_constants_mod::l_init_constants;
  using comorph_constants_mod::l_con_ref;
  using comorph_constants_mod::l_sub_ref;
  using comorph_constants_mod::l_fus_ref;
  using comorph_constants_mod::l_con_0;
  using comorph_constants_mod::l_sub_0;
  using comorph_constants_mod::l_fus_0;
  using comorph_constants_mod::melt_temp;
  using comorph_constants_mod::l_cv_rain;
  using comorph_constants_mod::l_cv_cf;
  using comorph_constants_mod::l_cv_snow;
  using comorph_constants_mod::l_cv_graup;
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::n_cond_species_liq;
  using comorph_constants_mod::n_cond_species_ice;
  using comorph_constants_mod::i_cond_cl;
  using comorph_constants_mod::i_cond_rain;
  using comorph_constants_mod::i_cond_cf;
  using comorph_constants_mod::i_cond_snow;
  using comorph_constants_mod::i_cond_graup;
  using comorph_constants_mod::cond_params;
  using comorph_constants_mod::params_cl;
  using comorph_constants_mod::params_rain;
  using comorph_constants_mod::params_cf;
  using comorph_constants_mod::params_snow;
  using comorph_constants_mod::params_graup;
  using comorph_constants_mod::i_cl;
  using comorph_constants_mod::i_rain;
  using comorph_constants_mod::i_cf;
  using comorph_constants_mod::i_snow;
  using comorph_constants_mod::i_graup;
  using comorph_constants_mod::cp_vap;
  using comorph_constants_mod::cp_liq;
  using comorph_constants_mod::cp_ice;
  using comorph_constants_mod::rho_liq;
  using comorph_constants_mod::rho_ice;
  using comorph_constants_mod::rho_rim;
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using comorph_constants_mod::k_top_init;
  const std::string routinename = "SET_DEPENDENT_CONSTANTS";
  std::string str;
  [[maybe_unused]] int i_cond = uninit_value<int>();
  l_init_constants = true;
  newline = std::string(1, '\n');
  if ((!(nx_full > 0))) {
    throw std::runtime_error("set_dependent_constants: lines 74-76 not ported (not run in the BOMEX reference)");
  }
  if ((!(ny_full > 0))) {
    throw std::runtime_error("set_dependent_constants: lines 79-81 not ported (not run in the BOMEX reference)");
  }
  if ((!(k_top_conv > k_bot_conv))) {
    throw std::runtime_error("set_dependent_constants: lines 84-87 not ported (not run in the BOMEX reference)");
  }
  if ((!(((k_top_init >= k_bot_conv) && (k_top_init <= k_top_conv))))) {
    throw std::runtime_error("set_dependent_constants: lines 90-93 not ported (not run in the BOMEX reference)");
  }
  l_sub_ref = (l_con_ref + l_fus_ref);
  l_con_0 = (l_con_ref + (((cp_liq - cp_vap)) * melt_temp));
  l_fus_0 = (l_fus_ref + (((cp_ice - cp_liq)) * melt_temp));
  l_sub_0 = (l_con_0 + l_fus_0);
  n_cond_species = 0;
  n_cond_species = (n_cond_species + 1);
  i_cond_cl = n_cond_species;
  if (l_cv_rain) {
    n_cond_species = (n_cond_species + 1);
    i_cond_rain = n_cond_species;
  }
  n_cond_species_liq = n_cond_species;
  if (l_cv_cf) {
    n_cond_species = (n_cond_species + 1);
    i_cond_cf = n_cond_species;
  }
  if (l_cv_snow) {
    n_cond_species = (n_cond_species + 1);
    i_cond_snow = n_cond_species;
  }
  if (l_cv_graup) {
    n_cond_species = (n_cond_species + 1);
    i_cond_graup = n_cond_species;
  }
  n_cond_species_ice = (n_cond_species - n_cond_species_liq);
  cond_params = A1<cond_params_pt_type>(1, n_cond_species);
  cond_params(i_cond_cl).pt = &params_cl;
  if (l_cv_rain) cond_params(i_cond_rain).pt = &params_rain;
  if (l_cv_cf) cond_params(i_cond_cf).pt = &params_cf;
  if (l_cv_snow) cond_params(i_cond_snow).pt = &params_snow;
  if (l_cv_graup) cond_params(i_cond_graup).pt = &params_graup;
  { const int _e1 = n_cond_species;
  for (i_cond = 1; i_cond <= _e1; ++i_cond) {
    { const auto _c2 = cond_params(i_cond).pt->i_frzmlt;
    if (_c2 == i_cl) {
      cond_params(i_cond).pt->i_cond_frzmlt = i_cond_cl;
    }
    else if (_c2 == i_rain) {
      cond_params(i_cond).pt->i_cond_frzmlt = i_cond_rain;
    }
    else if (_c2 == i_cf) {
      cond_params(i_cond).pt->i_cond_frzmlt = i_cond_cf;
    }
    else if (_c2 == i_snow) {
      cond_params(i_cond).pt->i_cond_frzmlt = i_cond_snow;
    }
    else if (_c2 == i_graup) {
      cond_params(i_cond).pt->i_cond_frzmlt = i_cond_graup;
    }
    else {
      raise_fatal(std::string(routinename), std::string((std::string((std::string((std::string("Freezing or melting condensed water species i_frzmlt ") + std::string("is set to an unrecognised species indicator."))) + std::string(newline))) + std::string(ftrim(std::string(fadjustl(std::string(str))))))));
    }
    }
    if ((cond_params(i_cond).pt->i_cond_frzmlt == 0)) {
      throw std::runtime_error("set_dependent_constants: lines 194-197 not ported (not run in the BOMEX reference)");
    } else if ((bool(cond_params(i_cond).pt->l_ice) == bool(cond_params(cond_params(i_cond).pt->i_cond_frzmlt).pt->l_ice))) {
      throw std::runtime_error("set_dependent_constants: lines 201-206 not ported (not run in the BOMEX reference)");
    }
    if (cond_params(i_cond).pt->l_ice) {
      cond_params(i_cond).pt->cp = cp_ice;
      cond_params(i_cond).pt->rho = rho_ice;
    } else {
      cond_params(i_cond).pt->cp = cp_liq;
      cond_params(i_cond).pt->rho = rho_liq;
    }
  } }
  if ((i_cond_graup > 0)) {
    cond_params(i_cond_graup).pt->rho = rho_rim;
  }
  return;
}

}  // namespace lfric::physics::cm
