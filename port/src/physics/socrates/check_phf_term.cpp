// check_phf_term (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/check_phf_term.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"

namespace lfric::physics {

// check_phf_term (check_phf_term.f90 lines 30-260)
void check_phf_term(int& ierr, lg l_aerosol, int n_aerosol, int* i_aerosol_parametrization_p, int* n_aerosol_phf_term_p, int* n_phase_term_aerosol_prsc_p, lg l_cloud, int n_condensed, int* i_condensed_param_p, int* i_phase_cmp_p, int* condensed_n_phf_p, int n_phase_term_drop_prsc, int n_phase_term_ice_prsc, int n_order_phase, lg l_henyey_greenstein_pf, lg l_rescale, int n_order_forward, lg l_solar_phf, int n_order_phase_solar, int nd_aerosol_species, int nd_condensed) {
  using rad_pcf::i_err_fatal;
  using rad_pcf::i_normal;
  using rad_pcf::ip_ackerman_stephens;
  using rad_pcf::ip_aerosol_param_dry;
  using rad_pcf::ip_aerosol_param_moist;
  using rad_pcf::ip_aerosol_param_phf_dry;
  using rad_pcf::ip_drop_pade_2;
  using rad_pcf::ip_aerosol_param_phf_moist;
  using rad_pcf::ip_ice_adt;
  using rad_pcf::ip_aerosol_unparametrized;
  using rad_pcf::ip_ice_adt_10;
  using rad_pcf::ip_drop_unparametrized;
  using rad_pcf::ip_ice_fu_ir;
  using rad_pcf::ip_ice_fu_phf;
  using rad_pcf::ip_ice_fu_solar;
  using rad_pcf::ip_phase_ice;
  using rad_pcf::ip_ice_unparametrized;
  using rad_pcf::ip_phase_water;
  using rad_pcf::ip_ps_size_phf;
  using rad_pcf::ip_slingo_schr_ice_phf;
  using rad_pcf::ip_slingo_schr_phf;
  using rad_pcf::ip_slingo_schrecker;
  using rad_pcf::ip_slingo_schrecker_ice;
  using rad_pcf::ip_ice_pade_2_phf;
  using errormessagelength_mod::errormessagelength;
  Fa<int, 1> i_aerosol_parametrization(i_aerosol_parametrization_p, 1, nd_aerosol_species);
  Fa<int, 1> n_aerosol_phf_term(n_aerosol_phf_term_p, 1, nd_aerosol_species);
  Fa<int, 1> n_phase_term_aerosol_prsc(n_phase_term_aerosol_prsc_p, 1, nd_aerosol_species);
  Fa<int, 1> i_condensed_param(i_condensed_param_p, 1, nd_condensed);
  Fa<int, 1> i_phase_cmp(i_phase_cmp_p, 1, nd_condensed);
  Fa<int, 1> condensed_n_phf(condensed_n_phf_p, 1, nd_condensed);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "CHECK_PHF_TERM";
  [[maybe_unused]] lg l_inadequate = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int n_order_required = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage(errormessagelength, ' ');
  if (l_henyey_greenstein_pf) {
    n_order_required = 1;
  } else {
    if (l_rescale) {
      n_order_required = std::max<int>(n_order_phase, n_order_forward);
    } else {
      n_order_required = n_order_phase;
    }
    if (l_solar_phf) {
      n_order_required = std::max<int>(n_order_phase, n_order_phase_solar);
      if (l_rescale) n_order_required = (n_order_required + 1);
    }
  }
  if (l_aerosol) {
    l_inadequate = false;
    { const int _e1 = n_aerosol;
    for (j = 1; j <= _e1; ++j) {
      if ((((i_aerosol_parametrization(j) == ip_aerosol_param_dry)) || ((i_aerosol_parametrization(j) == ip_aerosol_param_moist)))) {
      } else if ((((i_aerosol_parametrization(j) == ip_aerosol_param_phf_dry)) || ((i_aerosol_parametrization(j) == ip_aerosol_param_phf_moist)))) {
        l_inadequate = ((n_order_required > n_aerosol_phf_term(j)));
      } else if ((i_aerosol_parametrization(j) == ip_aerosol_unparametrized)) {
        l_inadequate = ((n_order_required > n_phase_term_aerosol_prsc(j)));
      }
      if (l_inadequate) {
        ierr = i_err_fatal;
        /* F2C-UNSUPPORTED (line 192): statement kind goto */
        throw std::runtime_error("check_phf_term: line 192 not ported (statement kind goto)");
      }
    } }
  }
  if (l_cloud) {
    l_inadequate = false;
    { const int _e2 = n_condensed;
    for (j = 1; j <= _e2; ++j) {
      if ((i_phase_cmp(j) == ip_phase_water)) {
        if (((((i_condensed_param(j) == ip_slingo_schrecker)) || ((i_condensed_param(j) == ip_ackerman_stephens))) || ((i_condensed_param(j) == ip_drop_pade_2)))) {
        } else if ((((i_condensed_param(j) == ip_slingo_schr_phf)) || ((i_condensed_param(j) == ip_ps_size_phf)))) {
          l_inadequate = ((n_order_required > condensed_n_phf(j)));
        } else if ((i_condensed_param(j) == ip_drop_unparametrized)) {
          l_inadequate = ((n_order_required > n_phase_term_drop_prsc));
        }
        if (l_inadequate) {
          ierr = i_err_fatal;
          /* F2C-UNSUPPORTED (line 220): statement kind goto */
          throw std::runtime_error("check_phf_term: line 220 not ported (statement kind goto)");
        }
      } else if ((i_phase_cmp(j) == ip_phase_ice)) {
        if (((((((i_condensed_param(j) == ip_slingo_schrecker_ice)) || ((i_condensed_param(j) == ip_ice_adt))) || ((i_condensed_param(j) == ip_ice_fu_solar))) || ((i_condensed_param(j) == ip_ice_fu_ir))) || ((i_condensed_param(j) == ip_ice_adt_10)))) {
        } else if (((((i_condensed_param(j) == ip_slingo_schr_ice_phf)) || ((i_condensed_param(j) == ip_ice_fu_phf))) || ((i_condensed_param(j) == ip_ice_pade_2_phf)))) {
          l_inadequate = ((n_order_required > condensed_n_phf(j)));
        } else if ((i_condensed_param(j) == ip_ice_unparametrized)) {
          l_inadequate = ((n_order_required > n_phase_term_ice_prsc));
        }
        if (l_inadequate) {
          ierr = i_err_fatal;
          /* F2C-UNSUPPORTED (line 245): statement kind goto */
          throw std::runtime_error("check_phf_term: line 245 not ported (statement kind goto)");
        }
      }
    } }
  }
  if ((ierr != i_normal)) {
    throw std::runtime_error("check_phf_term: error exit (ereport): " + ftrim(cmessage));
  }
}

}  // namespace lfric::physics
