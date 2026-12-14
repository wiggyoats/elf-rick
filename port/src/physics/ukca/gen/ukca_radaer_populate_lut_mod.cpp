// ukca_radaer_populate_lut_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_radaer_populate_lut_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_radaer_lut.hpp"
#include "physics/um/modules/ukca_option_mod.hpp"

namespace lfric::physics::uk {

// ukca_radaer_populate_lut (ukca_radaer_populate_lut_mod.f90 lines 52-256)
void ukca_radaer_populate_lut(int aerosol_band, int wavelength_band, int& n_x, int& n_nr, int& n_ni, int npd_x, int npd_nr, int npd_ni, double stdev, double x_min, double x_max, double nr_min, double nr_max, double ni_min, double ni_max, double ni_c, double* ukca_absorption_p, double* ukca_scattering_p, double* ukca_asymmetry_p, double* volume_fraction_p, int& icode, std::string cmessage) {
  using ukca_radaer_lut::ukca_lut;
  using ukca_option_mod::i_ukca_radaer_prescribe_ssa;
  using ukca_option_mod::do_not_prescribe;
  V3<double> ukca_absorption{ukca_absorption_p, 0, (npd_x) - (0) + 1, 0, (npd_ni) - (0) + 1, 0, (npd_nr) - (0) + 1};
  V3<double> ukca_scattering{ukca_scattering_p, 0, (npd_x) - (0) + 1, 0, (npd_ni) - (0) + 1, 0, (npd_nr) - (0) + 1};
  V3<double> ukca_asymmetry{ukca_asymmetry_p, 0, (npd_x) - (0) + 1, 0, (npd_ni) - (0) + 1, 0, (npd_nr) - (0) + 1};
  V1<double> volume_fraction{volume_fraction_p, 0};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_RADAER_POPULATE_LUT";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  icode = 0;
  if ((n_x > npd_x)) {
    throw std::runtime_error("ukca_radaer_populate_lut: lines 123-126 not ported (not run in the BOMEX reference)");
  }
  if ((n_nr > npd_nr)) {
    throw std::runtime_error("ukca_radaer_populate_lut: lines 130-133 not ported (not run in the BOMEX reference)");
  }
  if ((n_ni > npd_ni)) {
    throw std::runtime_error("ukca_radaer_populate_lut: lines 137-140 not ported (not run in the BOMEX reference)");
  }
  ukca_lut(aerosol_band, wavelength_band).stdev = stdev;
  n_x = (n_x + 1);
  n_nr = (n_nr + 1);
  if ((i_ukca_radaer_prescribe_ssa != do_not_prescribe)) {
    n_ni = 1;
  } else {
    n_ni = (n_ni + 1);
  }
  ukca_lut(aerosol_band, wavelength_band).n_x = n_x;
  ukca_lut(aerosol_band, wavelength_band).n_nr = n_nr;
  ukca_lut(aerosol_band, wavelength_band).n_ni = n_ni;
  ukca_lut(aerosol_band, wavelength_band).x_min = x_min;
  ukca_lut(aerosol_band, wavelength_band).x_max = x_max;
  ukca_lut(aerosol_band, wavelength_band).nr_min = nr_min;
  ukca_lut(aerosol_band, wavelength_band).nr_max = nr_max;
  if ((n_nr > 1)) {
    ukca_lut(aerosol_band, wavelength_band).incr_nr = (((nr_max - nr_min)) / static_cast<double>((n_nr - 1)));
  } else {
    ukca_lut(aerosol_band, wavelength_band).incr_nr = 0.0;
  }
  if ((i_ukca_radaer_prescribe_ssa != do_not_prescribe)) {
    ukca_lut(aerosol_band, wavelength_band).ni_min = 0.0;
    ukca_lut(aerosol_band, wavelength_band).ni_max = 0.0;
    ukca_lut(aerosol_band, wavelength_band).ni_c = 0.0;
  } else {
    ukca_lut(aerosol_band, wavelength_band).ni_min = ni_min;
    ukca_lut(aerosol_band, wavelength_band).ni_max = ni_max;
    ukca_lut(aerosol_band, wavelength_band).ni_c = ni_c;
  }
  if ((i_ukca_radaer_prescribe_ssa != do_not_prescribe)) {
    throw std::runtime_error("ukca_radaer_populate_lut: lines 196-202 not ported (not run in the BOMEX reference)");
  } else {
    ukca_lut(aerosol_band, wavelength_band).ukca_absorption = palloc(A3<double>(1, n_x, 1, n_ni, 1, n_nr));
    ukca_lut(aerosol_band, wavelength_band).ukca_scattering = palloc(A3<double>(1, n_x, 1, n_ni, 1, n_nr));
    ukca_lut(aerosol_band, wavelength_band).ukca_asymmetry = palloc(A3<double>(1, n_x, 1, n_ni, 1, n_nr));
    ukca_lut(aerosol_band, wavelength_band).volume_fraction = palloc(A1<double>(1, n_x));
  }
  if ((i_ukca_radaer_prescribe_ssa != do_not_prescribe)) {
    throw std::runtime_error("ukca_radaer_populate_lut: lines 220-229 not ported (not run in the BOMEX reference)");
  } else {
    { const int _e1 = n_nr;
    for (k = 1; k <= _e1; ++k) {
      { const int _e2 = n_ni;
      for (j = 1; j <= _e2; ++j) {
        { const int _e3 = n_x;
        for (i = 1; i <= _e3; ++i) {
          ukca_lut(aerosol_band, wavelength_band).ukca_absorption(i, j, k) = ukca_absorption((i - 1), (j - 1), (k - 1));
          ukca_lut(aerosol_band, wavelength_band).ukca_scattering(i, j, k) = ukca_scattering((i - 1), (j - 1), (k - 1));
          ukca_lut(aerosol_band, wavelength_band).ukca_asymmetry(i, j, k) = ukca_asymmetry((i - 1), (j - 1), (k - 1));
        } }
      } }
    } }
  }
  { const int _e4 = n_x;
  for (i = 1; i <= _e4; ++i) {
    ukca_lut(aerosol_band, wavelength_band).volume_fraction(i) = volume_fraction((i - 1));
  } }
  return;
}

}  // namespace lfric::physics::uk
