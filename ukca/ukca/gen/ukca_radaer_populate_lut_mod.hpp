// ukca_radaer_populate_lut_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_radaer_populate_lut(int aerosol_band, int wavelength_band, int& n_x, int& n_nr, int& n_ni, int npd_x, int npd_nr, int npd_ni, double stdev, double x_min, double x_max, double nr_min, double nr_max, double ni_min, double ni_max, double ni_c, double* ukca_absorption_p, double* ukca_scattering_p, double* ukca_asymmetry_p, double* volume_fraction_p, int& icode, std::string cmessage);

}  // namespace lfric::physics::uk
