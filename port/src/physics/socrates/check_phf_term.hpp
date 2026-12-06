// check_phf_term (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void check_phf_term(int& ierr, lg l_aerosol, int n_aerosol, int* i_aerosol_parametrization_p, int* n_aerosol_phf_term_p, int* n_phase_term_aerosol_prsc_p, lg l_cloud, int n_condensed, int* i_condensed_param_p, int* i_phase_cmp_p, int* condensed_n_phf_p, int n_phase_term_drop_prsc, int n_phase_term_ice_prsc, int n_order_phase, lg l_henyey_greenstein_pf, lg l_rescale, int n_order_forward, lg l_solar_phf, int n_order_phase_solar, int nd_aerosol_species, int nd_condensed);

}  // namespace lfric::physics
